// Run main-new in the same process as the original, electrically continuous CTS
// netlist. Only the geometry is split. Boundary terminals are NOT STA cells.
#include "integration.hpp"
#include "joint_incremental.hpp"
#include "joint_rc.hpp"
#include "routing_flow.hpp"
#include "F3dgrTimingBridge.h"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "odb/db.h"
#include "ord/OpenRoad.hh"

#include <array>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <vector>

namespace {
using f3dgr::embedded::Problem;
using f3dgr::timing::TimingSnapshot;

void check(bool ok, const std::string& msg)
{
  if (!ok) throw std::runtime_error("Pin3D joint: " + msg);
}

struct Projection
{
  std::vector<std::vector<const sta::Pin*>> pins;
  std::vector<const sta::Net*> parents;
  std::vector<int> drivers;
  std::vector<pin3d::rc::Side> sides;

  grt::F3dgrTimingBridge bridge(ord::OpenRoad* ord)
  {
    return {ord->getSta(),std::move(pins),std::move(drivers),
            ord->getLogger(),true,std::move(parents)};
  }
};

struct Joint : Projection
{
  Problem p;
  int bottom = 0;
  std::vector<int> levels;  // original OpenDB routing levels, zero based

  // Partition by electrical parent. The retained bridge only installs RC.
  // Both bridges see the same live whole-design OpenSTA graph.
  Projection select(const char* path)
  {
    std::ifstream in(path);
    check(bool(in), "missing active subnet list");
    std::set<std::string> active;
    for (std::string s; in>>s;)
      check(active.insert(s).second,"duplicate active subnet "+s);
    check(in.eof() && !in.bad(), "invalid active subnet list");
    std::map<const sta::Net*,bool> scope;
    std::vector<bool> keep;
    for (size_t i=0; i<p.nets.size(); ++i) {
      const bool route = active.erase(p.nets[i].name)!=0;
      check(scope.emplace(parents[i],route).first->second == route,
            "active list splits an electrical parent");
      keep.push_back(route);
    }
    check(active.empty(), "unknown active subnet");
    auto split=[&](auto& rows) {
      std::decay_t<decltype(rows)> inactive;
      size_t dest=0;
      for (size_t i=0;i<rows.size();++i) {
        if (!keep[i]) inactive.push_back(std::move(rows[i]));
        else {
          if (dest!=i) rows[dest]=std::move(rows[i]);
          ++dest;
        }
      }
      rows.resize(dest);
      return inactive;
    };
    const char* portals=std::getenv("PIN3D_JOINT_RETAINED_PORTALS");
    check(portals, "missing retained sharing portal input");
    std::ifstream cells(portals);
    check(bool(cells), "cannot read retained sharing portal input");
    pin3d::recordRetainedInputs(p,split(p.nets),cells);
    printf("PIN3D_JOINT_RETAINED boxes=%zu portals=%zu\n",
           p.pin3d_retained_boxes.size(),p.pin3d_retained_portals.size());
    return {split(pins),split(parents),split(drivers),split(sides)};
  }

  // Collapse the fixed access stack, preserving the actual cut resistance.
  // The same mapping is used on every route-bound timing callback.
  void projectRC(TimingSnapshot& s) const
  {
    check(s.valid && s.passive_hbt && s.nets.size() == p.nets.size()
          && s.constrained_endpoints > 0, "missing full-stack STA snapshot");
    const auto wire_r = s.layer_r_ohm_per_um, wire_c = s.layer_c_ff_per_um;
    const auto cut_r = s.via_r_ohm, cut_c = s.via_c_ff;
    s.layer_r_ohm_per_um.clear();
    s.layer_c_ff_per_um.clear();
    s.via_r_ohm.clear();
    s.via_c_ff.clear();
    for (int i = 0; i < int(levels.size()); ++i) {
      const int k = levels[i];
      const int end = i+1 < int(levels.size()) ? levels[i+1] : k+1;
      check(k >= 0 && end > k && end <= int(cut_r.size()) && end <= int(cut_c.size()),
            "bad RC level map");
      check(wire_r.at(k) > 0 && wire_c.at(k) > 0, "missing set_layer_rc for " + p.layers[i].name);
      s.layer_r_ohm_per_um.push_back(wire_r[k]);
      s.layer_c_ff_per_um.push_back(wire_c[k]);
      s.via_r_ohm.push_back(std::accumulate(cut_r.begin()+k, cut_r.begin()+end, 0.0));
      s.via_c_ff.push_back(std::accumulate(cut_c.begin()+k, cut_c.begin()+end, 0.0));
    }
  }

  void read(std::istream& in, ord::OpenRoad* ord, bool checkpoint)
  {
    auto* block = ord->getDb()->getChip()->getBlock();
    auto* dbnet = ord->getDbNetwork();
    std::string magic;
    int layers, nets, tile, bonds, obstacles, ox, oy;
    in >> magic >> p.db_units_per_micron >> p.grid_origin_x_dbu >> p.grid_origin_y_dbu
       >> tile >> p.x_grids >> p.y_grids >> layers >> bottom >> nets;
    check(in && magic == "PIN3D_JOINT_V1" && p.db_units_per_micron == block->getDbUnitsPerMicron()
          && tile > 0 && p.x_grids >= 2 && p.y_grids >= 2 && layers <= 128
          && bottom >= 3 && bottom+2 <= layers && nets > 0, "invalid header");
    const auto cells = static_cast<long long>(p.x_grids) * p.y_grids;
    check(cells <= std::numeric_limits<int>::max()/layers, "grid index overflow");
    auto& cfg = p.three_d;
    cfg.enabled = cfg.has_physical_model = cfg.has_bonding_resources = true;
    cfg.num_tiers = 2;
    cfg.allowed_tier_transition = {{true,true},{true,true}};
    cfg.transition_penalty = {{0,0},{0,0}};
    cfg.layer_grid_x.assign(layers, p.x_grids);
    cfg.layer_grid_y.assign(layers, p.y_grids);
    cfg.is_hbt_entry_layer.assign(layers, false);
    cfg.tiers.resize(2);
    cfg.bonding_resources.resize(1);
    auto& br = cfg.bonding_resources[0];
    in >> ox >> oy >> p.hbt_pitch_x_dbu >> p.hbt_pitch_y_dbu >> br.num_x >> br.num_y
       >> obstacles >> bonds;
    const long long sites = static_cast<long long>(br.num_x)*br.num_y;
    check(in && br.num_x>0 && br.num_y>0 && sites<=std::numeric_limits<int>::max()
          && obstacles>=0 && bonds>=0 && bonds<=sites-obstacles
          && p.hbt_pitch_x_dbu>0 && p.hbt_pitch_y_dbu>0, "invalid HBT grid");
    p.pin3d_site_x=ox;
    p.pin3d_site_y=oy;
    p.pin3d_tile=tile;
    p.hbt_pitch_dbu = p.hbt_pitch_x_dbu;
    br.origin_x = double(ox-p.grid_origin_x_dbu)/tile - 0.5;
    br.origin_y = double(oy-p.grid_origin_y_dbu)/tile - 0.5;
    br.pitch_x = double(p.hbt_pitch_x_dbu)/tile;
    br.pitch_y = double(p.hbt_pitch_y_dbu)/tile;
    br.lower_access_layer = bottom-1;
    br.upper_access_layer = bottom;
    br.capture_radius = 0.51*std::max(br.pitch_x,br.pitch_y);
    cfg.hbt_total = sites-obstacles;
    std::set<std::pair<int,int>> used;
    for (int i=0; i<obstacles+bonds; ++i) {
      int x, y;
      in >> x >> y;
      check(in && x>=0 && x<br.num_x && y>=0 && y<br.num_y && used.emplace(x,y).second,
            "duplicate or invalid HBT seed/mask");
      br.blocked_sites.emplace_back(x,y);
      if (i>=obstacles)
        p.existing_hbts.push_back({"T"+std::to_string(i-obstacles),0,x,y,
                                   ox+x*p.hbt_pitch_x_dbu,oy+y*p.hbt_pitch_y_dbu});
    }
    for (int axis=0; axis<2; ++axis) {
      auto& lengths = axis ? p.y_edge_lengths : p.x_edge_lengths;
      lengths.resize((axis?p.y_grids:p.x_grids)-1);
      for (int& v : lengths) { in >> v; check(in && v>0, "bad grid spacing"); }
    }
    for (int i=0; i<layers; ++i) {
      int die = i>=bottom;
      cfg.layer_to_tier.push_back(die);
      cfg.layer_to_die.push_back(die);
      cfg.tiers[die].tier_id = die;
      cfg.tiers[die].name = die ? "top" : "bottom";
      cfg.tiers[die].layer_ids.push_back(i);
      auto& l = p.layers.emplace_back();
      int tracks;
      in >> l.name >> l.direction >> l.width_dbu >> l.spacing_dbu >> l.minimum_length >> tracks;
      check(in && (l.direction==0 || l.direction==1) && l.width_dbu>0 && tracks>0, "invalid layer");
      auto* tech = ord->getDb()->getTech()->findLayer(l.name.c_str());
      check(tech && tech->getRoutingLevel()>0, "unknown metal "+l.name);
      levels.push_back(tech->getRoutingLevel()-1);
      l.width = double(l.width_dbu) / p.db_units_per_micron;
      auto& t = l.direction ? l.track_x_dbu : l.track_y_dbu;
      t.resize(tracks);
      for (int& v:t) in >> v;
      l.capacity.resize(cells);
      for (auto& c:l.capacity) { in >> c; check(in && c>=0 && std::isfinite(c),"invalid capacity"); }
    }
    std::set<const sta::Pin*> seen;
    for (int n=0; n<nets; ++n) {
      auto& net = p.nets.emplace_back();
      int count, split;
      std::string parent;
      in >> net.name >> std::quoted(parent) >> net.input_die >> split >> count;
      check(in && count>=2 && (net.input_die==0 || net.input_die==1), "invalid subnet");
      auto* logical = block->findNet(parent.c_str());
      check(logical, "missing parent "+parent);
      parents.push_back(dbnet->dbToSta(logical));
      if (checkpoint) sides.push_back({parent,{}});
      net.input_is_presplit = split;
      auto& terminals = pins.emplace_back();
      int driver=-1;
      for (int j=0; j<count; ++j) {
        auto& t = net.terminals.emplace_back();
        char kind;
        std::string inst, pin;
        int naccess;
        in >> kind >> std::quoted(inst) >> std::quoted(pin) >> t.is_driver >> naccess;
        check(in && naccess>0 && (!t.is_driver || driver<0), "invalid driver or AP on "+parent);
        if (t.is_driver) driver=j;
        t.name=net.name+"/p"+std::to_string(j);
        const sta::Pin* real=nullptr;
        if (kind=='H') {
          t.is_hbt_boundary=true;
          t.hbt_instance_name=inst;
          t.hbt_pin_name=net.input_die ? "TOP" : "BOT";
        } else if (kind=='I') {
          auto* cell=block->findInst(inst.c_str());
          auto* it=cell ? cell->findITerm(pin.c_str()) : nullptr;
          check(it && it->getNet()==logical,"bad ITerm "+inst+"/"+pin);
          real=dbnet->dbToSta(it);
        } else {
          auto* bt=block->findBTerm(pin.c_str());
          check(kind=='B' && bt && bt->getNet()==logical,"bad BTerm "+pin);
          real=dbnet->dbToSta(bt);
        }
        check(kind=='H' || (real && seen.insert(real).second), "missing or repeated STA pin on "+parent);
        if (checkpoint) sides.back().keys.push_back(pin3d::rc::key(kind,inst,pin));
        terminals.push_back(real);
        t.preferred_access_point=0;
        t.access_points.resize(naccess);
        for (auto& ap:t.access_points) {
          in >> ap.layer >> ap.x >> ap.y;
          check(in && ap.layer>=0 && ap.layer<layers && cfg.layer_to_die[ap.layer]==net.input_die
                && ap.x>=0 && ap.x<p.x_grids && ap.y>=0 && ap.y<p.y_grids,"bad AP on "+parent);
        }
      }
      check(driver>=0,"undriven "+parent);
      drivers.push_back(driver);
    }
    check(int(p.nets.size())==nets && (in>>std::ws).eof(), "trailing or truncated data");
  }

  size_t write(const char* path, const f3dgr::api::Solution& solution, int callbacks) const
  {
    using namespace f3dgr::api;
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << "PIN3D_JOINT_ROUTES_V1 " << solution.existing_hbt_moves.size() << ' ' << callbacks << '\n';
    for (const auto& m:solution.existing_hbt_moves)
      out << m.instance_name << ' ' << m.before_x_dbu << ' ' << m.before_y_dbu << ' '
          << m.x_dbu << ' ' << m.y_dbu << '\n';
    // A borrowed route is one logical net in STA, but three isolated
    // components in DRT. The two crossing edges are *not* routing guides.
    using Parts = std::array<const SubNetSolution*,3>;
    std::vector<Parts> routes(p.nets.size(), Parts{});
    std::vector<const NetSolution*> borrowed;
    for (const auto& net:solution.nets) {
      const int n=net.original_net_id;
      check(n>=0 && n<int(p.nets.size()) && !routes[n][0] && net.original_net_name==p.nets[n].name,
            "unknown or duplicate route "+net.original_net_name);
      const auto& input=p.nets[n];
      if (net.sharing_mode==SharingMode::SameDie) {
        check(net.hbts.empty() && net.subnets.size()==1 && net.subnets[0].role==SubNetRole::Original
              && net.subnets[0].die==input.input_die, "invalid original subnet "+input.name);
        routes[n][0]=&net.subnets[0];
        continue;
      }
      check(!f3dgr::pin3dNoSharing() && !input.input_is_presplit
            && net.sharing_mode==SharingMode::BorrowOtherDie && net.hbts.size()==2
            && net.subnets.size()==3, "illegal borrowing topology "+input.name);
      for (const auto& part:net.subnets) {
        const int k=int(part.role)-int(SubNetRole::SN0);
        check(k>=0 && k<3 && !routes[n][k] && part.die==(input.input_die ^ (k==1))
              && part.terminals.empty()==(k==1), "invalid borrowed subnet "+input.name);
        routes[n][k]=&part;
      }
      borrowed.push_back(&net);
    }
    if (!f3dgr::pin3dNoSharing())
      out << "PIN3D_SHARING_V1 " << borrowed.size() << '\n';
    for (const auto* net:borrowed) {
      const int n=net->original_net_id;
      const auto& input=p.nets[n];
      out << input.name;
      for (auto role:{SubNetRole::SN0,SubNetRole::SN2}) {
        const HbtPlacement* found=nullptr;
        for (const auto& bond:net->hbts)
          if (orderedRolePair(bond.first_role,bond.second_role)==orderedRolePair(role,SubNetRole::SN1))
            found=&bond;
        check(found && found->lower.layer==bottom && found->upper.layer==bottom+1
              && found->lower.x==found->upper.x && found->lower.y==found->upper.y,
              "invalid HBT handoff "+input.name);
        out << ' ' << found->lower.x << ' ' << found->lower.y;
      }
      out << '\n';
      std::unordered_map<std::string,size_t> ids;
      for (size_t i=0; i<input.terminals.size(); ++i) ids.emplace(input.terminals[i].name,i);
      for (int k:{0,2}) {
        const auto& pins=routes[n][k]->terminals;
        out << pins.size();
        for (const auto& pin:pins) {
          auto it=ids.find(pin.name);
          check(it!=ids.end() && (k==0 || !input.terminals[it->second].is_driver),
                "bad terminal membership "+input.name);
          out << ' ' << it->second;
          ids.erase(it);
        }
        out << '\n';
      }
      check(ids.empty(),"missing borrowed net pins "+input.name);
    }
    std::ofstream points(std::string(path) + ".points");
    points.exceptions(std::ios::failbit | std::ios::badbit);
    for (const auto& [id, ap] : solution.local_points) {
      const auto& input = p.nets.at(id);
      check(!routes[id][0] && !input.input_is_presplit &&
            p.three_d.layer_to_die.at(ap.layer - 1) == input.input_die,
            "inconsistent local point on " + input.name);
      points << input.name << ' ' << ap.layer - 1 << ' ' << ap.x << ' ' << ap.y << '\n';
    }
    points.close();
    printf("PIN3D_LOCAL_POINTS count=%zu\n", solution.local_points.size());
    out << "PIN3D_ROUTES_V1 " << p.nets.size()+2*borrowed.size() << '\n';
    for (size_t i=0; i<p.nets.size(); ++i) {
      const auto& net=p.nets[i];
      const bool split=routes[i][1]!=nullptr;
      for (int k=0; k<(split?3:1); ++k) {
        // Local nets without a route require a common GCell in the adapter.
        const auto* route=routes[i][k];
        out << net.name;
        if (split) out << '_' << k;
        out << ' ' << (route ? route->segments.size() : 0) << '\n';
        if (!route) continue;
        for (const auto& edge:route->segments) {
          const auto& a=edge.begin;
          const auto& b=edge.end;
          for (int level:{a.layer,b.layer})
            check(level>0 && level<=int(p.layers.size())
                  && p.three_d.layer_to_die[level-1]==route->die, "route escaped "+net.name);
          out << a.layer-1 << ' ' << a.x << ' ' << a.y << ' ' << b.layer-1 << ' ' << b.x << ' ' << b.y << '\n';
        }
      }
    }
    out.close();
    return 2*borrowed.size();
  }
};
}  // namespace

int pin3d_joint_route(const char* input, const char* output, const char* flute, int threads)
{
  check(f3dgr::pin3dMode() && f3dgr::routing_flow::timing3d(), "required Pin3D timing3d policy missing");
  auto* ord=ord::OpenRoad::openRoad();
  Joint j;
  const char* checkpoint=std::getenv("PIN3D_JOINT_RC_OUT");
  const char* previous=std::getenv("PIN3D_JOINT_RC_IN");
  const char* active=std::getenv("PIN3D_JOINT_ACTIVE");
  check(bool(previous)==bool(active) && (!previous || checkpoint),
        "incremental route requires RC_IN, RC_OUT and ACTIVE together");
  std::ifstream in(input);
  j.read(in,ord,checkpoint!=nullptr);
  auto& p=j.p;
  const std::set<const sta::Net*> all(j.parents.begin(),j.parents.end());
  Projection retained;
  std::vector<pin3d::rc::Network> restored, final_rc;
  if (previous) {
    retained=j.select(active);
    std::ifstream src(previous,std::ios::binary);
    check(bool(src), "cannot open previous RC checkpoint");
    restored=pin3d::rc::Reader(src).replay(retained.sides);
    if (!restored.empty()) {
      auto fixed=retained.bridge(ord);
      check(fixed.injectNetworks(restored), "retained physical RC injection failed");
    }
  }
  const auto logical = j.parents;
  const std::set<const sta::Net*> expected(logical.begin(), logical.end());
  check(!all.count(nullptr) && expected.size()+restored.size()==all.size()
        && expected.size() + p.existing_hbts.size() == p.nets.size(),
        "invalid logical parent set");
  auto bridge=j.bridge(ord);
  check(bridge.exportSnapshot(p.nets.empty() ? "route_injected" : "placement_estimate",p.timing),
        "OpenSTA export failed");
  j.projectRC(p.timing);
  auto& br=p.three_d.bonding_resources.front();
  br.resistance=p.timing.via_r_ohm.at(j.bottom-1);
  br.capacitance=p.timing.via_c_ff.at(j.bottom-1);
  check(br.resistance>0 && br.capacitance>=0,"invalid HBT RC");
  for (size_t i=0; i<p.layers.size(); ++i) {
    auto& l=p.layers[i];
    l.resistance_per_square=p.timing.layer_r_ohm_per_um[i]*l.width;
    l.capacitance_per_square_distance=p.timing.layer_c_ff_per_um[i]/l.width;
  }
  for (size_t i=0; i<p.nets.size(); ++i) {
    const auto& map=p.timing.nets.at(i);
    for (size_t k=0; k<p.nets[i].terminals.size(); ++k) {
      const int pin=map.terminal_pin.at(k);
      const double slack=pin<0 ? 0 : p.timing.pins.at(pin).ref_slack_ps;
      p.nets[i].terminals[k].slack=std::isfinite(slack) ? slack*1e-12 : 0;
    }
  }
  printf("PIN3D_JOINT_INPUT dies=2 nets=%zu bonds=%zu layers=%zu bottom=%d hbt_ohm=%.9g hbt_ff=%.9g constrained=%d\n",
         p.nets.size(),p.existing_hbts.size(),p.layers.size(),j.bottom,br.resistance,br.capacitance,
         p.timing.constrained_endpoints);
  f3dgr::embedded::RunOptions options;
  options.max_threads=threads;
  options.flute_lut_directory=flute;
  options.timing_enabled=true;
  int callbacks=0;
  std::set<const sta::Net*> sent;
  options.reference_timing=[&](const std::vector<f3dgr::timing::RcNetwork>& nets, TimingSnapshot& snap) {
    sent.clear();
    for (const auto& rc : nets)
      check(rc.net >= 0 && rc.net < int(logical.size()) && sent.insert(logical[rc.net]).second,
            "invalid or duplicate logical RC network");
    check(bridge.referenceTiming(nets,snap),"live RC injection or STA failed");
    j.projectRC(snap);
    if (checkpoint && sent.size()==expected.size()) final_rc=nets;
    printf("PIN3D_JOINT_CALLBACK id=%d networks=%zu worst_ps=%.6f tns_ps=%.6f\n",
           ++callbacks,nets.size(),snap.wns_ps,snap.tns_ps);
    return true;
  };
  f3dgr::api::Solution solution;
  if (!p.nets.empty()) {
    solution=f3dgr::embedded::run(p,options);
    check(callbacks>0 && bridge.hasRouteReference(),"timing3d ran without route-bound STA");
  } else {
    check(!restored.empty(),"empty replay");
    printf("PIN3D_JOINT_CALLBACK id=%d networks=%zu worst_ps=%.6f tns_ps=%.6f replay=1\n",
           ++callbacks,restored.size(),p.timing.wns_ps,p.timing.tns_ps);
  }
  check(sent == expected, "incomplete final physical RC snapshot");
  if (checkpoint) {
    check(final_rc.size()+restored.size()==all.size(), "incomplete RC checkpoint");
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(checkpoint,std::ios::binary);
    pin3d::rc::Writer writer(out,all.size());
    writer.append(retained.sides,restored);
    writer.append(j.sides,final_rc);
    out.close();
  }
  if (previous)
    printf("PIN3D_JOINT_RC_REPLAY retained=%zu active=%zu total=%zu\n",
           restored.size(),sent.size(),all.size());
  printf("PIN3D_JOINT_FINAL_RC parents=%zu expected=%zu\n", sent.size()+restored.size(),all.size());
  const auto added=j.write(output,solution,callbacks);
  if (!f3dgr::pin3dNoSharing())
    printf("    [pin3d-hbt] mandatory=%zu moved=%zu added=%zu sharing=on\n",
           p.existing_hbts.size(),solution.existing_hbt_moves.size(),added);
  printf("PIN3D_JOINT_COMPLETE callbacks=%d moves=%zu sharing=%d added=%zu\n",
         callbacks,solution.existing_hbt_moves.size(),!f3dgr::pin3dNoSharing(),added);
  return 0;
}
