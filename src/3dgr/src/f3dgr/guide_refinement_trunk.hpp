#pragma once
#include "guide_refinement_keep.hpp"
#include <exception>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace f3dgr::guide_post {
using Demand = std::unordered_map<Cell, int, CellHash>;
using Roots = std::vector<std::pair<Point, double>>;
inline std::pair<int, int> trunkPair(int die) {
  int h = 10, v = 16;
  if (const char *s = std::getenv("MYGR_GREPAIR_KEEP_TRUNK_PAIR")) {
    std::string text(s);
    auto split = text.find(',');
    if (split == std::string::npos)
      throw std::runtime_error("trunk pair needs two layers");
    h = std::stoi(text.substr(0, split));
    v = std::stoi(text.substr(split + 1));
  }
  auto pair = die ? std::pair{42 - v, 42 - h} : std::pair{h, v};
  const auto [lo, hi] = dieRange(die);
  if (pair.first < lo || pair.second < lo || pair.first > hi ||
      pair.second > hi || !horizontal(pair.first) || horizontal(pair.second))
    throw std::runtime_error("invalid trunk layer pair");
  return pair;
}
struct LowLayout {
  LowTiles low;
  std::vector<Box> boxes;
  int orphans = 0, corner = 0;
  LowLayout(const std::set<Point> &cells, const Weights2d &caps,
            const std::vector<std::vector<Point>> &spans,
            const PointSet &usable, int die, const Rc &rc) {
    low.pL = die ? 38 : 2;
    low.sL = die ? 36 : 4;
    low.wL = die ? 34 : 6;
    low.rx = rc.rh;
    low.ry = rc.rv;
    low.suppress = low.pL <= 2 && horizontal(low.pL);
    low.m1.insert(cells.begin(), cells.end());
    low.usable = usable;
    low.cap.insert(caps.begin(), caps.end());
    low.own[low.sL];
    low.own[low.wL];
    std::map<Point, Point> parent;
    for (auto p : cells)
      parent[p] = p;
    auto find = [&](Point p) {
      while (parent.at(p) != p) {
        parent[p] = parent.at(parent.at(p));
        p = parent.at(p);
      }
      return p;
    };
    for (auto p : cells)
      for (Point d : {Point{0, 1}, Point{1, 0}}) {
        if (low.pL <= 2 && (horizontal(low.pL) ? d[0] != 0 : d[1] != 0))
          continue;
        Point q{p[0] + d[0], p[1] + d[1]};
        if (parent.count(q))
          parent[find(p)] = find(q);
      }
    for (const auto &span : spans)
      for (size_t i = 1; i < span.size(); ++i)
        parent[find(span[i])] = find(span.front());
    // Stable geometric order replaces language-container iteration order.
    std::map<Point, std::vector<Point>> groups;
    for (auto p : cells)
      groups[find(p)].push_back(p);
    int tile = envInt("MYGR_GREPAIR_KEEP_TRUNK_TILE", 0);
    if (tile <= 0) {
      int x0 = cells.begin()->at(0), x1 = x0, y0 = cells.begin()->at(1),
          y1 = y0;
      for (auto p : cells) {
        x0 = std::min(x0, p[0]);
        x1 = std::max(x1, p[0]);
        y0 = std::min(y0, p[1]);
        y1 = std::max(y1, p[1]);
      }
      const double area = double(x1 - x0 + 1) * (y1 - y0 + 1);
      tile = std::max(
          7, int(std::nearbyint(7 * std::sqrt(0.168 * area / cells.size()))));
    }
    std::map<Point, int> ids;
    for (const auto &[id, pillar] : groups) {
      long long sx = 0, sy = 0;
      for (auto p : pillar) {
        sx += p[0];
        sy += p[1];
      }
      Point key{int(sx / int(pillar.size()) / tile),
                int(sy / int(pillar.size()) / tile)};
      auto [it, added] = ids.emplace(key, int(ids.size()));
      (void)added;
      const int t = it->second;
      low.pil[t].push_back(pillar);
      for (auto p : pillar) {
        low.lab[p] = t;
        low.own[low.sL][p] = t;
      }
    }
    for (auto p : cells) {
      const int t = low.lab.at(p);
      for (Point d : {Point{1, 1}, Point{1, -1}}) {
        Point q{p[0] + d[0], p[1] + d[1]};
        auto it = low.lab.find(q);
        if (it == low.lab.end() || it->second == t ||
            low.lab.count({q[0], p[1]}) || low.lab.count({p[0], q[1]}))
          continue;
        Point c = horizontal(low.wL) ? Point{q[0], p[1]} : Point{p[0], q[1]};
        if (low.ok(low.wL, c, t) && low.ok(low.wL, p, t)) {
          low.own[low.wL][p] = t;
          low.own[low.wL][c] = t;
          boxes.push_back({low.wL, std::min(p[0], c[0]), std::min(p[1], c[1]),
                           std::max(p[0], c[0]), std::max(p[1], c[1])});
          ++corner;
        }
      }
    }
    std::vector<std::pair<int, int>> order;
    for (const auto &[t, pillars] : low.pil) {
      int count = 0;
      for (const auto &p : pillars)
        count += p.size();
      order.push_back({-count, t});
    }
    std::sort(order.begin(), order.end());
    for (auto [count, t] : order) {
      (void)count;
      auto [next, n] = low.route(t);
      append(boxes, next);
      orphans += n;
    }
    std::map<Point, std::set<int>> touch;
    for (auto b : boxes) {
      touch[{b.x1, b.y1}].insert(b.L);
      touch[{b.x2, b.y2}].insert(b.L);
    }
    for (auto p : cells) {
      touch[p].insert(low.pL);
      touch[p].insert(low.sL);
    }
    for (const auto &[p, layers] : touch)
      append(boxes, stack(p, *layers.begin(), *layers.rbegin()));
  }
};
inline bool componentsOf(const std::vector<Box> &boxes, const Pins &pins,
                         int lo, int hi, Components &c) {
  std::vector<Box> unused;
  return kept_rects(boxes, pins, lo, hi, unused, true, &c);
}
inline std::optional<std::pair<Roots, std::vector<Box>>>
pickRoots(const LowTiles &low, const std::vector<Box> &base, const Pins &pins,
          int lo, int hi, Point root, const Weights2d &caps) {
  std::vector<Box> extra;
  Roots roots;
  const int upper = low.wL + (low.wL > low.sL ? 2 : -2);
  for (int round = 0; round < 8; ++round) {
    auto all = base;
    append(all, extra);
    Components components;
    if (!componentsOf(all, pins, lo, hi, components))
      return std::nullopt;
    std::unordered_map<Cell, int, CellHash> cells;
    std::vector<int> ids;
    std::map<int, std::vector<Point>> points;
    std::map<std::pair<int, Point>, std::set<int>> layers;
    for (auto [c, id] : components.cells) {
      cells[c] = id;
      if (c[2] != low.sL && c[2] != low.wL)
        continue;
      if (!points.count(id))
        ids.push_back(id);
      auto &ls = layers[{id, xy(c)}];
      if (ls.empty())
        points[id].push_back(xy(c));
      ls.insert(c[2]);
    }
    std::map<int, double> loads;
    for (auto [p, cap] : caps) {
      auto it = cells.find({p[0], p[1], low.sL});
      if (it != cells.end())
        loads[it->second] += cap;
    }
    auto clash = [&](Point p, int id, int L) {
      for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy) {
          auto it = cells.find({p[0] + dx, p[1] + dy, L});
          if (it != cells.end() && it->second != id)
            return true;
        }
      return false;
    };
    roots.clear();
    std::vector<Box> add;
    for (int id : ids) {
      const auto &ps = points.at(id);
      bool has_root = layers.count({id, root});
      if (loads[id] <= 0 && !has_root)
        continue;
      if (has_root) {
        roots.push_back({root, loads[id]});
        continue;
      }
      double sum = 0, cx = 0, cy = 0;
      for (auto p : ps) {
        double w = getWeight(caps, p) + 1e-3;
        sum += w;
        cx += w * p[0];
        cy += w * p[1];
      }
      cx /= sum;
      cy /= sum;
      std::optional<Point> best;
      double cost = 0;
      for (auto p : ps)
        if (!clash(p, id, upper) &&
            (layers.at({id, p}).count(low.wL) || !clash(p, id, low.wL))) {
          double c = std::abs(p[0] - cx) + std::abs(p[1] - cy) +
                     (((p[0] | p[1]) & 1) ? 0.5 : 0);
          if (!best || c < cost) {
            best = p;
            cost = c;
          }
        }
      if (best)
        roots.push_back({*best, loads[id]});
      else {
        auto p = ps.front();
        add.push_back({low.wL, p[0], p[1], p[0], p[1]});
      }
    }
    if (add.empty())
      break;
    append(extra, add);
  }
  return std::pair{std::move(roots), std::move(extra)};
}
using PointEdges = std::vector<std::pair<Point, Point>>;
inline PointEdges pdTree(const Roots &roots, Point root, double alpha,
                         double rx, double ry) {
  const auto distance = [&](Point a, Point b) {
    return rx * std::abs(a[0] - b[0]) + ry * std::abs(a[1] - b[1]);
  };
  std::vector<Point> nodes, parents;
  std::vector<double> costs;
  std::vector<bool> live;
  std::map<Point, double> dr{{root, 0}};
  for (auto [p, cap] : roots)
    if (p != root) {
      nodes.push_back(p);
      parents.push_back(root);
      costs.push_back(distance(p, root));
      live.push_back(true);
    }
  PointEdges edges;
  for (size_t count = 0; count < nodes.size(); ++count) {
    int best = -1;
    for (size_t k = 0; k < nodes.size(); ++k)
      if (live[k] && (best < 0 || costs[k] < costs[best]))
        best = k;
    if (best < 0)
      break;
    auto c = nodes[best], u = parents[best];
    live[best] = false;
    dr[c] = dr.at(u) + distance(c, u);
    edges.push_back({u, c});
    for (size_t k = 0; k < nodes.size(); ++k)
      if (live[k]) {
        double d = alpha * dr.at(c) + distance(c, nodes[k]);
        if (d < costs[k]) {
          costs[k] = d;
          parents[k] = c;
        }
      }
  }
  return edges;
}
inline std::vector<Box> trunkBoxes(const PointEdges &edges, int hL, int vL,
                                   const Demand &demand) {
  auto count = [&](Cell p) {
    auto it = demand.find(p);
    return it == demand.end() ? 0 : it->second;
  };
  auto load = [&](int y, int a, int b, int x, int c, int d) {
    long long n = 0;
    for (int u = std::min(a, b); u < std::max(a, b); ++u)
      n += count({u, y, hL});
    for (int v = std::min(c, d); v < std::max(c, d); ++v)
      n += count({x, v, vL});
    return n;
  };
  std::vector<Box> out;
  std::set<Point> nodes;
  for (auto [u, v] : edges) {
    bool first = load(u[1], u[0], v[0], v[0], u[1], v[1]) <=
                 load(v[1], u[0], v[0], u[0], u[1], v[1]);
    Point bend = first ? Point{v[0], u[1]} : Point{u[0], v[1]};
    if (u[0] != v[0])
      out.push_back(
          {hL, std::min(u[0], v[0]), bend[1], std::max(u[0], v[0]), bend[1]});
    if (u[1] != v[1])
      out.push_back(
          {vL, bend[0], std::min(u[1], v[1]), bend[0], std::max(u[1], v[1])});
    nodes.insert(u);
    nodes.insert(v);
    nodes.insert(bend);
  }
  for (auto p : nodes)
    append(out, stack(p, hL, vL));
  return out;
}
inline std::optional<std::pair<std::vector<Box>, int>>
connectTrunk(const std::vector<Box> &base, const std::vector<Box> &trunk,
             const Roots &roots, int tL, int sL, int hL, int vL,
             const Pins &pins, int lo, int hi, const Demand &demand) {
  std::vector<Box> extra;
  std::vector<Point> nodes;
  for (auto [p, c] : roots)
    nodes.push_back(p);
  int spurs = 0;
  if (nodes.empty())
    return std::nullopt;
  for (int round = 0; round < 8; ++round) {
    auto all = base;
    append(all, trunk);
    append(all, extra);
    Components c;
    if (!componentsOf(all, pins, lo, hi, c))
      return std::nullopt;
    int nonempty = 0;
    for (const auto &group : c.groups)
      nonempty += !group.empty();
    if (c.groups.size() == 1 || nonempty == 1)
      return std::pair{std::move(extra), spurs};
    for (const auto &group : c.groups) {
      if (group.empty() ||
          std::find(group.begin(), group.end(), 0) != group.end())
        continue;
      if (c.covered.at(group.front()).empty())
        return std::nullopt;
      Point p = xy(c.covered[group.front()].front());
      auto distance = [&](Point q) {
        return std::abs(p[0] - q[0]) + std::abs(p[1] - q[1]);
      };
      auto u =
          *std::min_element(nodes.begin(), nodes.end(), [&](Point a, Point b) {
            return distance(a) < distance(b);
          });
      append(extra, trunkBoxes({{u, p}}, hL, vL, demand));
      append(extra, stack(p, sL, tL));
      nodes.push_back(p);
      ++spurs;
    }
  }
  return std::nullopt;
}
inline RepairResult repairTrunk(const std::vector<Box> &bg,
                                const BlockPins &pins, int die, const Rc &rc,
                                const PointSet &usable, const Demand &demand,
                                Stats &stats, const ElectricalObjective* electrical = nullptr,
                                const GuideFiniteCost* finite_cost = nullptr) {
  RepairResult best;
  const auto [lo, hi] = dieRange(die);
  const int pL = die ? 38 : 2, sL = die ? 36 : 4, wL = die ? 34 : 6;
  const auto [hL, vL] = trunkPair(die);
  const int tL = die ? std::min(hL, vL) : std::max(hL, vL);
  auto all_pins = pinLists(pins, true);
  auto pin_cells = pinLists(pins);
  // Full-family endpoint replay uses all real contacts. Use the same contact
  // domain for its diagnostic proxy; a single historical guide contact may
  // be disconnected while another contact on that same terminal is valid.
  const bool replay_contacts=finite_cost || enabled("MYGR_GUIDE_REPLAY_PIN_CONTACTS");
  const auto scoring_pins=replay_contacts?pinsForGuideReplay(pins):pins.pins;
  Pins scoring_cells;for(const auto& p:scoring_pins)scoring_cells.push_back(p.cells);
  auto caps = pinCaps(pins);
  std::vector<Box> original;
  GuideReplayBranch base_branch;
  if (!kept_rects(bg, all_pins, lo, hi, original, true,nullptr,nullptr,&base_branch)) {
    best.reason = "trunk_base_replay";
    return best;
  }
  if(base_branch==GuideReplayBranch::M1Lateral)++stats["trunk_base_m1_fallback"];
  double cap0=0;
  const auto E0 = delayOf(electrical ? bg : original, scoring_cells, caps, pins.root, rc, &cap0, electrical != nullptr);
  const double j0 = electrical ? electrical->value(E0,cap0,scoring_pins,pins.root) : 0.0;
  const auto m0 = meanMax(E0, scoring_pins, pins.root);
  if (!std::isfinite(m0.first) || !std::isfinite(j0)) {
    best.reason = "trunk_base_replay";
    return best;
  }
  const auto s0 = score(E0, E0, scoring_pins, pins.root);
  const double wire0 = wireLength(original);
  std::vector<Box> pin_keep;
  if (finite_cost) {
    // A retained-tree alternative may prune unused guide channels, but keeps
    // every previously covered real pin/HBT contact. This adds guide access
    // points, not new timing endpoints or duplicate pin capacitances.
    const auto covered = cellsOf(bg);
    for (const auto& pin : pins.pins)
      for (const auto* contacts : {&pin.cells, &pin.real})
        for (auto c : *contacts)
          if (covered.count(c)) pin_keep.push_back({c[2],c[0],c[1],c[0],c[1]});
    uniqueBoxes(pin_keep);
  }
  std::set<Point> pcells;
  for (auto b : bg)
    if (b.L == pL)
      for (int x = b.x1; x <= b.x2; ++x)
        for (int y = b.y1; y <= b.y2; ++y)
          pcells.insert({x, y});
  if (pcells.empty()) {
    best.reason = "trunk_skip_pinlayer";
    return best;
  }
  Weights2d cap;
  std::vector<std::vector<Point>> spans;
  std::vector<int> hbts;
  Pins strict, plain;
  for (size_t k = 0; k < pins.pins.size(); ++k) {
    if (pins.hbt[k]) {
      hbts.push_back(k);
      strict.push_back(all_pins[k]);
      continue;
    }
    if (std::none_of(pin_cells[k].begin(), pin_cells[k].end(),
                     [&](Cell c) { return c[2] == pL; })) {
      best.reason = "trunk_skip_pinlayer";
      return best;
    }
    std::vector<Point> q;
    for (auto c : all_pins[k])
      if (c[2] == pL && pcells.count(xy(c)))
        q.push_back(xy(c));
    if (q.empty()) {
      best.reason = "trunk_skip_pinlayer";
      return best;
    }
    if (int(k) != pins.root)
      cap[q.front()] += pins.pins[k].cap;
    if (q.size() > 1)
      spans.push_back(q);
    strict.push_back({Cell{q.front()[0], q.front()[1], pL}});
    plain.push_back(strict.back());
  }
  LowLayout low(pcells, cap, spans, usable, die, rc);
  auto base = std::move(low.boxes);
  const int lh = horizontal(wL) ? wL : sL, lv = horizontal(wL) ? sL : wL;
  for (const auto &q : spans)
    for (size_t i = 1; i < q.size(); ++i) {
      auto a = q[i - 1], b = q[i];
      Point c{b[0], a[1]};
      for (auto p : {a, b, c})
        append(base, stack(p, sL, wL));
      if (a[0] != b[0])
        base.push_back(
            {lh, std::min(a[0], b[0]), a[1], std::max(a[0], b[0]), a[1]});
      if (a[1] != b[1])
        base.push_back(
            {lv, b[0], std::min(a[1], b[1]), b[0], std::max(a[1], b[1])});
    }
  const auto root = xy(pins.chosen.at(pins.root));
  auto root_result = pickRoots(low.low, base, plain, lo, hi, root, cap);
  if (!root_result) {
    best.reason = "trunk_floating";
    return best;
  }
  auto [roots, extra] = std::move(*root_result);
  append(base, extra);
  Roots nodes = roots;
  std::vector<Box> stacks;
  for (auto [p, c] : roots)
    append(stacks, stack(p, sL, tL));
  for (int k : hbts) {
    auto c = pins.chosen[k];
    auto it = std::find_if(nodes.begin(), nodes.end(),
                           [&](const auto &x) { return x.first == xy(c); });
    if (it == nodes.end())
      nodes.push_back({xy(c), pins.pins[k].cap});
    else
      it->second = pins.pins[k].cap;
    append(stacks, stack(xy(c), c[2], tL));
  }
  const double maximum_wire = envDouble("MYGR_GREPAIR_KEEP_TRUNK_MAXWIRE", 1.3);
  best.reason = "trunk_no_form";
  // Candidate generation reads one immutable guide/demand state. Each trial
  // owns its geometry and RC workspace; preserve the historical alpha order
  // for score ties, diagnostic reasons and winner statistics.
  struct Trial {
    RepairResult result;
    RepairResult retained;
    int spurs = 0;
    std::exception_ptr error;
  };
  constexpr std::array<double, 3> alphas{0.4, 0.5, 0.7};
  std::array<Trial, 3> trials;
  auto evaluate = [&](int index) {
    auto &trial = trials[index];
    auto &result = trial.result;
    const double alpha = alphas[index];
    auto bx =
        trunkBoxes(pdTree(nodes, root, alpha, rc.rh, rc.rv), hL, vL, demand);
    append(bx, stacks);
    auto connected =
        connectTrunk(base, bx, nodes, tL, sL, hL, vL, strict, lo, hi, demand);
    if (!connected)
      return;
    auto final = base;
    append(final, bx);
    append(final, connected->first);
    final = coalesce(final);
    if (!preservesPinCells(bg, final, pins)) {
      result.reason = "trunk_lost_pin";
      return;
    }
    std::vector<Box> retained, strict_retained;
    if (!kept_rects(final, all_pins, lo, hi, retained, true) ||
        !kept_rects(final, strict, lo, hi, strict_retained, true)) {
      result.reason = "trunk_unreached";
      return;
    }
    if (wireLength(retained) > maximum_wire * wire0) {
      result.reason = "trunk_wire";
      return;
    }
    bool published_wire_ok = true;
    if (finite_cost) {
      // GuideProcessor replay joins touching runs and inserts access bridges.
      // The passive RC graph consumes explicit segments: publish those same
      // retained connections so that scoring and handoff describe one graph.
      // Their length is already included in the retained-tree budget above.
      append(final, retained);
      final = coalesce(final);
      // The explicit published form is prepared once more by downstream
      // routing. Replay selection is not assumed idempotent; charge that
      // form against the same baseline tree as the retained alternative.
      std::vector<Box> published_replay;
      published_wire_ok = kept_rects(final,all_pins,lo,hi,published_replay,true);
      if (!published_wire_ok) result.reason = "trunk_unreached";
      else if (wireLength(published_replay) > maximum_wire * wire0) {
        published_wire_ok = false;
        result.reason = "trunk_wire";
      }
    }
    double cap1=0;
    auto e = delayOf(electrical ? final : retained, scoring_cells, caps, pins.root, rc, &cap1, electrical != nullptr);
    const double j1 = electrical ? electrical->value(e,cap1,scoring_pins,pins.root) : 0.0;
    auto m = meanMax(e, scoring_pins, pins.root);
    auto s = score(E0, e, scoring_pins, pins.root);
    // Geometry and connectivity are constructed in parallel. The shared timing
    // journal is evaluated below in deterministic alpha order, after joining.
    const bool gain = finite_cost ? true : electrical ? std::isfinite(j1) && j1 < j0
        : s.valid && m.first < m0.first && m.second < m0.second && s.loss > s0.loss && s.wns >= s0.wns;
    if ((!finite_cost && !std::isfinite(m.first)) || !gain) {
      result.reason = "trunk_no_gain";
      return;
    }
    result.changed = published_wire_ok;
    result.tag = "TT";
    result.boxes = std::move(final);
    result.after = s;
    result.mean_after = m;
    result.electrical_before = j0;
    result.electrical_after = j1;
    trial.spurs = connected->second;
    if (finite_cost) {
      // Old unsplit TT scored a retained replay tree; a raw guide region can
      // yield a very different BFS tree. Offer the retained realization as
      // actual output geometry, alongside the existing materialized candidate.
      auto lean = retained;
      append(lean, pin_keep);
      lean = coalesce(lean);
      if (lean.size() == result.boxes.size() &&
          std::equal(lean.begin(),lean.end(),result.boxes.begin(),boxEqual)) return;
      if (!preservesPinCells(bg,lean,pins)) return;
      std::vector<Box> replay;
      if (!kept_rects(lean,all_pins,lo,hi,replay,true) ||
          wireLength(replay) > maximum_wire * wire0) return;
      auto& alternative = trial.retained;
      alternative.boxes = std::move(lean);
      alternative.tag = "TT_retained";
      alternative.changed = true;
      // Diagnostics are computed only if this form wins the finite comparison.
    }
  };
  int workers = 1;
#ifdef _OPENMP
  if (enabled("MYGR_GREPAIR_TRUNK_PARALLEL") && !omp_in_parallel())
    workers = std::min(3, omp_get_max_threads());
#pragma omp parallel for schedule(static) num_threads(workers) if(workers > 1)
#endif
  for (int i = 0; i < int(alphas.size()); ++i) {
    try {
      evaluate(i);
    } catch (...) {
      trials[i].error = std::current_exception();
    }
  }
  (void)workers;
  for (int i = 0; i < int(alphas.size()); ++i) {
    auto &trial = trials[i];
    if (trial.error)
      std::rethrow_exception(trial.error);
    for (auto* candidate : {&trial.result, &trial.retained}) {
      auto& result = *candidate;
      if (!result.reason.empty())
        best.reason = result.reason;
      if (result.changed && finite_cost) {
        if (candidate == &trial.retained) ++stats["trunk_retained_candidates"];
        result.endpoint_delta_ps=(*finite_cost)(result.boxes,
            result.tag+"_a"+std::to_string(int(std::lround(alphas[i]*100))));
        if (!std::isfinite(result.endpoint_delta_ps) || result.endpoint_delta_ps >= 0) {
          result.changed=false;
          best.reason="trunk_endpoint_no_gain";
        }
      }
      if (result.changed && (!best.changed || (finite_cost ?
            result.endpoint_delta_ps < best.endpoint_delta_ps : electrical ?
            result.electrical_after < best.electrical_after : result.after.loss > best.after.loss))) {
        best.changed = true;
        best.boxes = std::move(result.boxes);
        best.tag = result.tag;
        best.before = s0;
        best.after = result.after;
        best.mean_before = m0;
        best.mean_after = result.mean_after;
        best.electrical_before = result.electrical_before;
        best.electrical_after = result.electrical_after;
        best.endpoint_delta_ps = result.endpoint_delta_ps;
        stats["trunk_tiles"] = low.low.pil.size();
        stats["trunk_roots"] = roots.size();
        stats["trunk_spurs"] = trial.spurs;
        stats["trunk_orphans"] = low.orphans;
        stats["trunk_corner"] = low.corner;
        stats["trunk_alpha_percent"] = std::lround(alphas[i] * 100);
      }
    }
  }
  if (best.changed && best.tag == "TT_retained") {
    double cap1 = 0;
    const auto e = delayOf(best.boxes,scoring_cells,caps,pins.root,rc,&cap1,true);
    best.after = score(E0,e,scoring_pins,pins.root);
    best.mean_after = meanMax(e,scoring_pins,pins.root);
    best.electrical_before = j0;
    if (electrical) best.electrical_after = electrical->value(e,cap1,scoring_pins,pins.root);
    ++stats["trunk_retained_selected"];
  }
  return best;
}
} // namespace f3dgr::guide_post
