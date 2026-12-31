// SPDX-License-Identifier: BSD-3-Clause

#include "F3dgrTimingBridge.h"
#include "routing_flow.hpp"
#include "snapshot_query_cache.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <limits>
#include <set>
#include <unordered_map>
#include <utility>

#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "odb/db.h"
#include "ord/OpenRoad.hh"
#include "sta/ArcDelayCalc.hh"
#include "sta/Clock.hh"
#include "ClkInfo.hh"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/GraphDelayCalc.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Network.hh"
#include "sta/Parasitics.hh"
#include "sta/Path.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/Sta.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingModel.hh"
#include "sta/TableModel.hh"
#include "sta/TimingRole.hh"
#include "sta/Transition.hh"
#include "utl/Logger.h"

namespace grt {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

// Used only while the differential check recomputes at the caller's original
// thread count. It never changes the GRT OpenMP team or a process-wide setting.
thread_local bool reference_threads_preserved = false;

class ScopedReferenceThreads
{
 public:
  explicit ScopedReferenceThreads(sta::Sta* sta) : sta_(sta), saved_(sta->threadCount())
  {
    const char* value = std::getenv("MYGR_REFERENCE_STA_THREADS");
    if (reference_threads_preserved || value == nullptr) return;
    unsigned requested = 0;
    const char* end = value + std::strlen(value);
    const auto parsed = std::from_chars(value, end, requested);
    if (parsed.ec != std::errc{} || parsed.ptr != end || requested == 0)
      throw std::invalid_argument("MYGR_REFERENCE_STA_THREADS must be a positive integer");
    const unsigned count = std::min(saved_, requested);
    if (count != saved_) {
      sta_->setThreadCount(static_cast<int>(count));
      changed_ = true;
    }
  }
  ~ScopedReferenceThreads()
  {
    if (changed_) sta_->setThreadCount(static_cast<int>(saved_));
  }
  ScopedReferenceThreads(const ScopedReferenceThreads&) = delete;
  ScopedReferenceThreads& operator=(const ScopedReferenceThreads&) = delete;
 private:
  sta::Sta* sta_;
  unsigned saved_;
  bool changed_ = false;
};

// OpenSTA works in SI units; snapshots use ps / fF / ohm.
double secondsToPs(const float seconds)
{
  if (!std::isfinite(seconds) || std::fabs(seconds) >= sta::INF * 0.5f) {
    return seconds < 0.0f ? -kInf : kInf;
  }
  return static_cast<double>(seconds) * 1e12;
}

double elapsedSeconds(const std::chrono::steady_clock::time_point start)
{
  return std::chrono::duration<double>(std::chrono::steady_clock::now()
                                       - start)
      .count();
}

bool referenceProfileEnabled()
{
  static const bool enabled = [] {
    const char* value = std::getenv("MYGR_REFERENCE_PROFILE");
    return value != nullptr && std::atoi(value) != 0;
  }();
  return enabled;
}

bool ceffExportEnabled()
{
  static const bool enabled = [] {
    for (const char* name : {"MYGR_P17_CEFF", "MYGR_P17_CEFF2", "MYGR_P17_P1CLUSTER"}) {
      const char* value = std::getenv(name);
      if (value != nullptr && std::atoi(value) != 0) return true;
    }
    return false;
  }();
  return enabled;
}

// At fixed input slew an NLDM table is piecewise linear in capacitance.
// Export the union of both actual cap axes, retaining the concrete RF and
// input slew. Never use graph slew / screened arc delay as table anchors.
bool exportCeffCurve(const sta::GateTableModel* model,
                     const sta::Pvt* pvt,
                     const sta::LibertyCell* cell,
                     const sta::LibertyLibrary* library,
                     const sta::RiseFall* in_rf,
                     const sta::RiseFall* out_rf,
                     float in_slew,
                     ::f3dgr::ceff::DriverTable& out)
{
  if (model == nullptr || cell == nullptr || library == nullptr || in_rf == nullptr || out_rf == nullptr
      || !std::isfinite(in_slew) || in_slew < 0.0f
      || std::fabs(library->outputThreshold(out_rf) - 0.5) > 1e-6
      || std::fabs(library->slewLowerThreshold(out_rf) - 0.3) > 1e-6
      || std::fabs(library->slewUpperThreshold(out_rf) - 0.7) > 1e-6
      || std::fabs(library->slewDerateFromLibrary() - 1.0) > 1e-6) return false;
  std::vector<float> caps;
  for (const sta::TableModel* table : {model->delayModel(), model->slewModel()}) {
    if (table == nullptr) return false;
    for (const sta::TableAxis* axis : {table->axis1(), table->axis2(), table->axis3()}) {
      if (axis == nullptr) continue;
      if (axis->variable() == sta::TableAxisVariable::total_output_net_capacitance) {
        for (float cap : axis->values()) {
          if (!std::isfinite(cap) || cap < 0.0f) return false;
          caps.push_back(cap);
        }
      } else if (axis->variable() != sta::TableAxisVariable::input_net_transition
                 && axis->variable() != sta::TableAxisVariable::input_transition_time) {
        return false;  // Additional independent variables are not this 1D slice.
      }
    }
  }
  std::sort(caps.begin(), caps.end());
  caps.erase(std::unique(caps.begin(), caps.end()), caps.end());
  // A load-independent table or a singleton cap axis is constant in load.
  if (caps.size() < 2) {
    caps.push_back(0.0f);
    caps.push_back(caps.front() + 1e-15f);
    std::sort(caps.begin(), caps.end());
    caps.erase(std::unique(caps.begin(), caps.end()), caps.end());
  }
  for (float cap : caps) {
    auto lookup = [&](const sta::TableModel* table) {
      auto value = [&](const sta::TableAxis* axis) {
        return axis == nullptr ? 0.0f
            : axis->variable() == sta::TableAxisVariable::total_output_net_capacitance
                ? cap : in_slew;
      };
      return table->findValue(cell, pvt, value(table->axis1()),
                               value(table->axis2()), value(table->axis3()));
    };
    const float delay = lookup(model->delayModel());
    // Keep raw knots; clipping before interpolation changes a segment that
    // crosses zero. The core clips the queried slew, as gateDelay does.
    const float slew = lookup(model->slewModel());
    if (!std::isfinite(delay) || !std::isfinite(slew)) return false;
    out.cap_ff.push_back(static_cast<double>(cap) * 1e15);
    out.delay_ps.push_back(static_cast<double>(delay) * 1e12);
    out.slew_ps.push_back(static_cast<double>(slew) * 1e12);
  }
  out.input_rf = in_rf->index();
  out.output_rf = out_rf->index();
  out.input_slew_ps = static_cast<double>(in_slew) * 1e12;
  out.ok = true;
  return true;
}

bool sameCeffCurves(const std::vector<::f3dgr::ceff::DriverTable>& a,
                    const std::vector<::f3dgr::ceff::DriverTable>& b)
{
  if (a.size() != b.size()) return false;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (a[i].cap_ff != b[i].cap_ff || a[i].delay_ps != b[i].delay_ps
        || a[i].slew_ps != b[i].slew_ps || a[i].input_rf != b[i].input_rf
        || a[i].output_rf != b[i].output_rf
        || a[i].input_slew_ps != b[i].input_slew_ps || a[i].ok != b[i].ok) return false;
  }
  return true;
}

}  // namespace

F3dgrTimingBridge::F3dgrTimingBridge(
    sta::dbSta* sta,
    std::vector<std::vector<const sta::Pin*>> terminal_pins,
    std::vector<int> driver_terminal,
    utl::Logger* logger,
    bool passive_hbt,
    std::vector<const sta::Net*> logical_nets)
    : sta_(sta),
      terminal_pins_(std::move(terminal_pins)),
      driver_terminal_(std::move(driver_terminal)),
      logger_(logger),
      passive_hbt_(passive_hbt),
      logical_nets_(std::move(logical_nets))
{
}

// R1.1b (runtime plan): everything of the snapshot that depends only on the
// timing graph and the libraries is kept between exports; it is reused only
// when the graph's vertex and edge sequences are pointer-for-pointer the
// cached ones.  The Liberty slopes of a cell arc are pure functions of
// (input slews, load): they are recomputed only when one of those floats
// differs bitwise.  An export with a fresh cache is the old full export.
struct F3dgrExportCache
{
  struct EdgeRec
  {
    sta::Edge* edge = nullptr;
    int from = -1;
    int to = -1;
    bool clock_skip = false;
  };
  struct SlopeMemo
  {
    bool valid = false;
    float load = 0.0f;
    std::vector<float> in_slew;  // per gate-model arc, in arc order
    double slew_slope = 0.0;
    double out_slope = 0.0;
  };
  bool built = false;
  sta::Graph* graph = nullptr;
  std::vector<sta::Vertex*> vertices;
  std::vector<sta::Edge*> walk;  // every out edge in walk order (validation)
  std::unordered_map<const sta::Vertex*, int> vertex_id;
  std::vector<std::string> names;
  std::vector<const sta::LibertyLibrary*> pin_library;
  std::vector<double> pin_cap_ff;
  std::vector<char> start_candidate;  // isRegClk or no fanin arc
  std::vector<EdgeRec> edges;         // non-check edges into mapped vertices
  std::vector<SlopeMemo> memo;        // per kept (non clock) cell arc
  std::vector<int> arc_net, arc_sink;
  std::vector<double> arc_load_slope;
  std::vector<::f3dgr::timing::NetTimingMap> nets;
  std::vector<const sta::Pin*> net_driver_pin;  // nullptr: no reference load
  int unmapped_terminals = 0;
  bool rc_built = false;
  std::vector<double> layer_r, layer_c, via_r, via_c;
};

bool F3dgrTimingBridge::exportSnapshot(const char* source,
                                       ::f3dgr::timing::TimingSnapshot& out)
{
  static const bool no_cache = [] {
    const char* e = std::getenv("MYGR_STA_EXPORT_NO_CACHE");
    return e != nullptr && std::atoi(e) != 0;
  }();
  if (no_cache || !export_cache_) {
    export_cache_ = std::make_shared<F3dgrExportCache>();
  }
  return exportSnapshotWith(source, out, *export_cache_);
}

bool F3dgrTimingBridge::exportSnapshotWith(
    const char* source,
    ::f3dgr::timing::TimingSnapshot& out,
    F3dgrExportCache& cache)
{
  using ::f3dgr::timing::ArcKind;
  using ::f3dgr::timing::TimingArc;
  using ::f3dgr::timing::TimingPin;
  out = ::f3dgr::timing::TimingSnapshot{};
  out.passive_hbt = passive_hbt_;
  if (sta_ == nullptr) {
    return false;
  }
  const char* initial_tree_mode = std::getenv("MYGR_INITIAL_TREE");
  const bool initial_ceff_export
      = (::f3dgr::routing_flow::timing3d()
         || (initial_tree_mode != nullptr
             && std::strcmp(initial_tree_mode, "coreflow3d") == 0))
        && source != nullptr && std::strcmp(source, "placement_estimate") == 0;
  const auto sta_start = std::chrono::steady_clock::now();
  {
    const unsigned caller_threads = sta_->threadCount();
    ScopedReferenceThreads thread_scope(sta_);
    if (referenceProfileEnabled() && sta_->threadCount() != caller_threads)
      std::printf("[reference-threads] source=%s propagation=%u caller=%u omp_unchanged=1\n",
                  source, sta_->threadCount(), caller_threads);
    sta_->ensureGraph();
    sta_->ensureLevelized();
    sta_->updateTiming(false);
    sta_->findRequireds();
  }
  out.sta_seconds = elapsedSeconds(sta_start);

  const auto export_start = std::chrono::steady_clock::now();
  const bool profile = referenceProfileEnabled();
  bool reused_graph = false;
  double static_seconds = 0.0;
  double pins_seconds = 0.0;
  double arcs_seconds = 0.0;
  sta::Graph* graph = sta_->graph();
  sta::Network* network = sta_->network();
  sta::Scene* scene = sta_->cmdScene();
  sta::Mode* mode = sta_->cmdMode();
  if (graph == nullptr || network == nullptr || scene == nullptr) {
    return false;
  }
  sta_->ensureClkNetwork(mode);
  const sta::DcalcAPIndex ap
      = scene->dcalcAnalysisPtIndex(sta::MinMax::max());
  const sta::SceneSeq& scenes = sta_->scenes();
  static const bool bulk_export = [] {
    const char* value = std::getenv("MYGR_BULK_TIMING_EXPORT");
    return value != nullptr && std::atoi(value) != 0;
  }();
  static const bool check_bulk_export = [] {
    const char* value = std::getenv("MYGR_BULK_TIMING_EXPORT_CHECK");
    return value != nullptr && std::atoi(value) != 0;
  }();
  static const bool bulk_count_requested = [] {
    const char* value = std::getenv("MYGR_STA_EXPORT_COUNT_BULK");
    return value != nullptr && std::atoi(value) != 0;
  }();
  const bool bulk_counts = bulk_export && bulk_count_requested;
  const sta::SceneSet export_scenes = sta::Scene::sceneSet(scenes);
  std::size_t bulk_pin_queries = 0, bulk_arc_queries = 0;
  const auto check_bulk_value = [](float value, float reference) {
    if (value != reference && !(std::isnan(value) && std::isnan(reference)))
      throw std::runtime_error("bulk timing export differs from native query");
  };
  // updateTiming/findRequireds above completed this exact reference state.
  // No graph, constraint, parasitic or library mutation occurs until this
  // export returns. Use Sta::slack's same path order and scene reduction,
  // without re-entering findRequired for every vertex. Do not cache across
  // exports: the next reference injection may invalidate any timing cone.
  const auto read_slack = [&](sta::Vertex* vertex,
                              const sta::MinMax* min_max) -> sta::Slack {
    if (!bulk_export)
      return sta_->slack(vertex, min_max);
    sta::Slack result = sta::MinMax::min()->initValue();
    sta::VertexPathIterator paths(vertex, sta_);
    while (paths.hasNext()) {
      sta::Path* path = paths.next();
      const sta::Slack value = path->slack(sta_);
      if (path->minMax(sta_) == min_max
          && export_scenes.contains(path->scene(sta_))
          && sta::delayLess(value, result, sta_)) result = value;
    }
    const float value = sta::delayAsFloat(result);
    if (check_bulk_export)
      check_bulk_value(value, sta::delayAsFloat(sta_->slack(vertex, min_max)));
    ++bulk_pin_queries;
    return result;
  };
  const auto read_arc_delay = [&](sta::Edge* edge, sta::TimingArc* arc) {
    if (!bulk_export)
      return sta::delayAsFloat(sta_->arcDelay(edge, arc, ap));
    const float value = sta::delayAsFloat(graph->arcDelay(edge, arc, ap));
    if (check_bulk_export)
      check_bulk_value(value, sta::delayAsFloat(sta_->arcDelay(edge, arc, ap)));
    ++bulk_arc_queries;
    return value;
  };
  static const bool bulk_arrival_export = [] {
    const char* value = std::getenv("MYGR_STA_EXPORT_ARRIVAL_BULK");
    return value != nullptr && std::atoi(value) != 0;
  }();
  std::size_t bulk_arrival_queries = 0;
  const auto read_start_arrival = [&](sta::Vertex* vertex) {
    const auto native_arrival = [&]() {
      return sta::delayAsFloat(sta_->arrival(vertex,
          sta::RiseFallBoth::riseFall(), scenes, sta::MinMax::max()));
    };
    if (!bulk_arrival_export) return native_arrival();
    // Sta::arrival(Vertex*, riseFall, scenes, max), after the completed
    // updateTiming/findRequireds above: same path order, generated-clock
    // exclusion, scenes and delay comparison. No query-scope mutation or
    // cross-export caching. Avoid searchPreamble/findArrivals for every
    // startpoint when this entire reference state is already propagated.
    const sta::MinMax* min_max = sta::MinMax::max();
    sta::Arrival result = min_max->initValue();
    sta::VertexPathIterator paths(vertex, sta_);
    while (paths.hasNext()) {
      sta::Path* path = paths.next();
      if (!path->clkInfo(sta_)->isGenClkSrcPath()
          && path->minMax(sta_) == min_max
          && export_scenes.contains(path->scene(sta_))
          && sta::delayGreater(path->arrival(), result, min_max, sta_))
        result = path->arrival();
    }
    const float value = sta::delayAsFloat(result);
    if (check_bulk_export) check_bulk_value(value, native_arrival());
    ++bulk_arrival_queries;
    return value;
  };

  out.source = source;
  out.revision = ++revision_;
  if (const sta::LibertyLibrary* library = network->defaultLibertyLibrary()) {
    out.slew_lower = library->slewLowerThreshold(sta::RiseFall::rise());
    out.slew_upper = library->slewUpperThreshold(sta::RiseFall::rise());
    out.slew_derate = library->slewDerateFromLibrary();
  }
  out.corner = scene->name();
  double period = kInf;
  for (sta::Clock* clock : sta_->cmdSdc()->clocks()) {
    if (clock->period() > 0.0f) {
      period = std::min(period, static_cast<double>(clock->period()) * 1e12);
    }
  }
  out.period_ps = std::isfinite(period) ? period : 0.0;

  // Validate the static cache: same graph, same vertex and edge sequences.
  {
    std::vector<sta::Vertex*> vertices;
    vertices.reserve(cache.vertices.size());
    sta::VertexIterator iter(graph);
    while (iter.hasNext()) {
      vertices.push_back(iter.next());
    }
    bool same = cache.built && cache.graph == graph && vertices == cache.vertices;
    std::vector<sta::Edge*> walk;
    walk.reserve(cache.walk.size());
    for (sta::Vertex* vertex : vertices) {
      sta::VertexOutEdgeIterator edge_iter(vertex, graph);
      while (edge_iter.hasNext()) {
        walk.push_back(edge_iter.next());
      }
    }
    same = same && walk == cache.walk;
    reused_graph = same;
    if (!same) {
      const bool rc_built = cache.rc_built;
      auto layer_r = std::move(cache.layer_r), layer_c = std::move(cache.layer_c);
      auto via_r = std::move(cache.via_r), via_c = std::move(cache.via_c);
      cache = F3dgrExportCache{};
      cache.rc_built = rc_built;
      cache.layer_r = std::move(layer_r); cache.layer_c = std::move(layer_c);
      cache.via_r = std::move(via_r); cache.via_c = std::move(via_c);
      cache.graph = graph;
      cache.vertices = std::move(vertices);
      cache.walk = std::move(walk);
    }
  }
  const int pin_count = static_cast<int>(cache.vertices.size());
  const std::vector<sta::Vertex*>& vertices = cache.vertices;

  // connectedCap uses the native delay calculator's private workspace; keep
  // calls serial. A cell's multiple input arcs and the net load report query
  // the identical (driver pin, rise, scene, max) state within this export.
  // Dense vertex identities avoid string/pointer hash lookups on cell arcs.
  static const bool cache_loads = [] {
    const char* value = std::getenv("MYGR_STA_EXPORT_LOAD_CACHE");
    return value != nullptr && std::atoi(value) != 0;
  }();
  static const bool check_loads = [] {
    const char* value = std::getenv("MYGR_STA_EXPORT_LOAD_CACHE_CHECK");
    return value != nullptr && std::atoi(value) != 0;
  }();
  using Load = std::array<float, 2>;
  ::f3dgr::SnapshotQueryCache<Load> loads(cache_loads ? pin_count : 0);
  std::size_t load_checked = 0;
  const auto read_load = [&](const sta::Pin* pin, int id) {
    const auto native = [&] {
      Load value{};
      sta_->connectedCap(pin, sta::RiseFall::rise(), scene,
                         sta::MinMax::max(), value[0], value[1]);
      return value;
    };
    if (!cache_loads || id < 0) return native();
    const Load value = loads.get(static_cast<std::size_t>(id), native);
    if (check_loads) {
      const Load expected = native();
      if (std::memcmp(value.data(), expected.data(), sizeof(Load)) != 0)
        throw std::runtime_error("snapshot load cache differs from native query");
      ++load_checked;
    }
    return value;
  };

  if (!cache.built) {
    for (int id = 0; id < pin_count; ++id) {
      cache.vertex_id.emplace(vertices[id], id);
    }
    cache.names.resize(pin_count);
    cache.pin_library.assign(pin_count, nullptr);
    cache.pin_cap_ff.assign(pin_count, 0.0);
    for (int id = 0; id < pin_count; ++id) {
      sta::Vertex* vertex = vertices[id];
      const sta::Pin* pin = vertex->pin();
      cache.names[id] = network->pathName(pin);
      if (vertex->isBidirectDriver()) {
        cache.names[id] += "(driver)";
      }
      const sta::LibertyLibrary* library = network->defaultLibertyLibrary();
      if (const sta::LibertyPort* port = network->libertyPort(pin)) {
        library = port->libertyCell()->libertyLibrary();
        cache.pin_cap_ff[id]
            = static_cast<double>(port->capacitance(sta::MinMax::max())) * 1e15;
      }
      cache.pin_library[id] = library;
    }
    std::vector<int> indegree(pin_count, 0);
    for (int id = 0; id < pin_count; ++id) {
      sta::VertexOutEdgeIterator edge_iter(vertices[id], graph);
      while (edge_iter.hasNext()) {
        sta::Edge* edge = edge_iter.next();
        if (edge->role()->isTimingCheck()) {
          continue;
        }
        sta::Vertex* to_vertex = edge->to(graph);
        const auto to_it = cache.vertex_id.find(to_vertex);
        if (to_it == cache.vertex_id.end()) {
          continue;
        }
        F3dgrExportCache::EdgeRec rec;
        rec.edge = edge;
        rec.from = id;
        rec.to = to_it->second;
        rec.clock_skip = sta_->isClock(to_vertex->pin(), mode);
        if (!rec.clock_skip) {
          indegree[rec.to]++;
        }
        cache.edges.push_back(rec);
      }
    }
    cache.start_candidate.assign(pin_count, 0);
    for (int id = 0; id < pin_count; ++id) {
      cache.start_candidate[id] = vertices[id]->isRegClk() || indegree[id] == 0;
    }
    // Net / terminal mapping.
    std::vector<int> pin_net(pin_count, -1);
    std::vector<int> pin_terminal(pin_count, -1);
    std::vector<int> pin_driven_net(pin_count, -1);
    cache.nets.resize(terminal_pins_.size());
    cache.net_driver_pin.assign(terminal_pins_.size(), nullptr);
    for (std::size_t net = 0; net < terminal_pins_.size(); ++net) {
      ::f3dgr::timing::NetTimingMap& map = cache.nets[net];
      const auto& pins = terminal_pins_[net];
      const int driver
          = net < driver_terminal_.size() ? driver_terminal_[net] : -1;
      map.driver_terminal = driver;
      map.terminal_pin.assign(pins.size(), -1);
      for (std::size_t terminal = 0; terminal < pins.size(); ++terminal) {
        const sta::Pin* pin = pins[terminal];
        if (pin == nullptr) {
          cache.unmapped_terminals++;
          continue;
        }
        const bool is_driver = static_cast<int>(terminal) == driver;
        sta::Vertex* vertex = is_driver ? graph->pinDrvrVertex(pin)
                                        : graph->pinLoadVertex(pin);
        const auto it = cache.vertex_id.find(vertex);
        if (vertex == nullptr || it == cache.vertex_id.end()) {
          cache.unmapped_terminals++;
          continue;
        }
        map.terminal_pin[terminal] = it->second;
        if (is_driver) {
          pin_driven_net[it->second] = static_cast<int>(net);
        } else {
          pin_net[it->second] = static_cast<int>(net);
          pin_terminal[it->second] = static_cast<int>(terminal);
        }
      }
      if (driver >= 0 && driver < static_cast<int>(pins.size())
          && pins[driver] != nullptr) {
        map.clock = sta_->isClock(pins[driver], mode);
        cache.net_driver_pin[net] = pins[driver];
      }
      if (passive_hbt_ && net < logical_nets_.size() && logical_nets_[net])
        map.clock = sta_->isClock(logical_nets_[net], mode);
    }
    for (const auto& rec : cache.edges) {
      if (rec.clock_skip) {
        continue;
      }
      if (rec.edge->isWire()) {
        cache.arc_net.push_back(pin_net[rec.to]);
        cache.arc_sink.push_back(pin_terminal[rec.to]);
        cache.arc_load_slope.push_back(0.0);
      } else {
        cache.arc_net.push_back(pin_driven_net[rec.to]);
        cache.arc_sink.push_back(-1);
        double slope = 0.0;
        const sta::LibertyPort* port
            = network->libertyPort(vertices[rec.to]->pin());
        if (port != nullptr) {
          // ohm = s/F; 1 ps/fF = 1000 ohm.
          slope = static_cast<double>(port->driveResistance()) * 1e-3;
        }
        cache.arc_load_slope.push_back(slope);
      }
    }
    cache.memo.assign(cache.arc_net.size(), F3dgrExportCache::SlopeMemo{});
    cache.built = true;
  }

  // Vertices -> snapshot pins (dynamic: slack, slew, endpoint, arrival).
  if (profile) static_seconds = elapsedSeconds(export_start);
  const sta::VertexSet& endpoints = sta_->endpoints();
  out.pins.resize(pin_count);
  out.pin_cap_ff = cache.pin_cap_ff;
  for (int id = 0; id < pin_count; ++id) {
    sta::Vertex* vertex = vertices[id];
    TimingPin& timing_pin = out.pins[id];
    timing_pin.name = cache.names[id];
    const sta::Slack reference_slack = read_slack(vertex, sta::MinMax::max());
    timing_pin.ref_slack_ps = secondsToPs(sta::delayAsFloat(reference_slack));
    {
      double slew = 0.0;
      const sta::RiseFall* slew_rf = sta::RiseFall::rise();
      for (const sta::RiseFall* rf : sta::RiseFall::range()) {
        const double candidate
            = sta::delayAsFloat(graph->slew(vertex, rf, ap));
        if (candidate > slew) {
          slew = candidate;
          slew_rf = rf;
        }
      }
      timing_pin.ref_slew_ps = slew * 1e12;
      if (const sta::LibertyLibrary* library = cache.pin_library[id]) {
        timing_pin.slew_lower = library->slewLowerThreshold(slew_rf);
        timing_pin.slew_upper = library->slewUpperThreshold(slew_rf);
        timing_pin.slew_derate = library->slewDerateFromLibrary();
      }
    }
    timing_pin.endpoint = endpoints.find(vertex) != endpoints.end();
    if (timing_pin.endpoint) {
      out.endpoints++;
      // Same native Slack value and fuzzy comparison as
      // Sta::endpointViolationCount, before conversion to snapshot ps.
      if (bulk_counts && sta::delayLess(reference_slack, 0.0, sta_))
        ++out.setup_violations;
      if (std::isfinite(timing_pin.ref_slack_ps)) {
        out.constrained_endpoints++;
      }
    }
  }

  // Propagated arcs (timing checks excluded; arcs into the clock network
  // dropped so clock arrivals stay frozen at the reference values).
  if (profile) pins_seconds = elapsedSeconds(export_start) - static_seconds;
  out.arcs.reserve(cache.arc_net.size());
  out.arc_reference_delay_ps.reserve(cache.arc_net.size());
  std::size_t kept = 0;
  for (const auto& rec : cache.edges) {
    if (rec.clock_skip) {
      out.skipped_clock_arcs++;
      continue;
    }
    sta::Edge* edge = rec.edge;
    double delay = 0.0;
    for (sta::TimingArc* arc : edge->timingArcSet()->arcs()) {
      delay = std::max(
          delay,
          static_cast<double>(read_arc_delay(edge, arc)));
    }
    TimingArc timing_arc;
    timing_arc.from = rec.from;
    timing_arc.to = rec.to;
    timing_arc.kind = edge->isWire() ? ArcKind::Net : ArcKind::Cell;
    timing_arc.net = cache.arc_net[kept];
    timing_arc.sink = cache.arc_sink[kept];
    timing_arc.load_slope_ps_per_ff = cache.arc_load_slope[kept];
    if (!edge->isWire()) {
      // Model G: d delay / d input slew at the reference point, by a
      // forward difference on the Liberty table (pvt cancels in the ratio).
      const Load connected_load = read_load(vertices[rec.to]->pin(), rec.to);
      const float load = connected_load[0] + connected_load[1];
      F3dgrExportCache::SlopeMemo& memo = cache.memo[kept];
      std::vector<float> in_slews;
      for (sta::TimingArc* arc : edge->timingArcSet()->arcs()) {
        sta::GateTimingModel* model
            = arc->gateModel(scene, sta::MinMax::max());
        const sta::RiseFall* in_rf = arc->fromEdge()->asRiseFall();
        if (model == nullptr || in_rf == nullptr) {
          continue;
        }
        in_slews.push_back(sta::delayAsFloat(
            graph->slew(vertices[rec.from], in_rf, ap)));
      }
      const bool hit = memo.valid
                       && std::memcmp(&memo.load, &load, sizeof(float)) == 0
                       && memo.in_slew.size() == in_slews.size()
                       && (in_slews.empty()
                           || std::memcmp(memo.in_slew.data(),
                                          in_slews.data(),
                                          sizeof(float) * in_slews.size())
                                  == 0);
      if (hit) {
        timing_arc.slew_slope = memo.slew_slope;
        timing_arc.out_slew_load_slope_ps_per_ff = memo.out_slope;
      } else {
        std::size_t k = 0;
        for (sta::TimingArc* arc : edge->timingArcSet()->arcs()) {
          sta::GateTimingModel* model
              = arc->gateModel(scene, sta::MinMax::max());
          const sta::RiseFall* in_rf = arc->fromEdge()->asRiseFall();
          if (model == nullptr || in_rf == nullptr) {
            continue;
          }
          const float in_slew = in_slews[k++];
          const float step = std::max(1e-12f, 0.1f * in_slew);
          float d0 = 0.0f, d1 = 0.0f, out_slew = 0.0f, out_slew0 = 0.0f;
          model->gateDelay(nullptr, in_slew, load, d0, out_slew0);
          model->gateDelay(nullptr, in_slew + step, load, d1, out_slew);
          if (std::isfinite(d0) && std::isfinite(d1)) {
            timing_arc.slew_slope = std::max(
                timing_arc.slew_slope, static_cast<double>((d1 - d0) / step));
          }
          // rho_d: d output slew / d load (s/F -> ps/fF is x1e-3).
          const float cap_step = std::max(1e-16f, 0.1f * load);
          float d2 = 0.0f, out_slew2 = 0.0f;
          model->gateDelay(nullptr, in_slew, load + cap_step, d2, out_slew2);
          if (std::isfinite(out_slew0) && std::isfinite(out_slew2)) {
            timing_arc.out_slew_load_slope_ps_per_ff = std::max(
                timing_arc.out_slew_load_slope_ps_per_ff,
                static_cast<double>((out_slew2 - out_slew0) / cap_step) * 1e-3);
          }
        }
        memo.valid = true;
        memo.load = load;
        memo.in_slew = std::move(in_slews);
        memo.slew_slope = timing_arc.slew_slope;
        memo.out_slope = timing_arc.out_slew_load_slope_ps_per_ff;
      }
      static const int ceff_min_fanout = [] {
        const char* value = std::getenv("MYGR_P17_P1CLUSTER_MIN_FANOUT");
        return value != nullptr ? std::max(1, std::atoi(value)) : 200;
      }();
      if ((ceffExportEnabled() || initial_ceff_export) && timing_arc.net >= 0
          && timing_arc.net < static_cast<int>(terminal_pins_.size())
          && (initial_ceff_export
              || terminal_pins_[timing_arc.net].size() > static_cast<std::size_t>(ceff_min_fanout))) {
        const auto* pin = vertices[rec.to]->pin();
        const auto* pvt = scene->sdc()->pvt(network->instance(pin), sta::MinMax::max());
        if (pvt == nullptr) pvt = scene->sdc()->operatingConditions(sta::MinMax::max());
        for (sta::TimingArc* arc : edge->timingArcSet()->arcs()) {
          const auto* in_rf = arc->fromEdge()->asRiseFall();
          const auto* out_rf = arc->toEdge()->asRiseFall();
          ::f3dgr::ceff::DriverTable curve;
          const float in_slew = in_rf != nullptr
              ? sta::delayAsFloat(sta_->graphDelayCalc()->edgeFromSlew(
                    vertices[rec.from], in_rf, edge, scene, sta::MinMax::max())) : -1.0f;
          // Lookup scaling follows the scene model's owner. DMP threshold
          // conventions follow the link driver library, as OpenSTA does.
          const auto* scene_arc = arc->sceneArc(scene->libertyIndex(sta::MinMax::max()));
          if (!exportCeffCurve(arc->gateTableModel(scene, sta::MinMax::max()),
                               pvt, scene_arc->from()->libertyCell(),
                               arc->from()->libertyCell()->libertyLibrary(),
                               in_rf, out_rf, in_slew, curve)) {
            timing_arc.ceff_drivers.clear();
            break;  // The whole collapsed arc must have one consistent mode.
          }
          static const bool ceff_diag = [] {
            const char* value = std::getenv("MYGR_P17_CEFF_DIAG");
            return value != nullptr && std::atoi(value) != 0;
          }();
          if (ceff_diag) {
            printf("    [ceff-nldm] net=%d from=%s to=%s in_rf=%d out_rf=%d input_slew_ps=%.12g knots=%zu caps_ff=",
                   timing_arc.net, cache.names[rec.from].c_str(), cache.names[rec.to].c_str(),
                   curve.input_rf, curve.output_rf, curve.input_slew_ps, curve.cap_ff.size());
            for (double value : curve.cap_ff) printf("%.12g,", value);
            printf(" delay_ps=");
            for (double value : curve.delay_ps) printf("%.12g,", value);
            printf(" slew_ps=");
            for (double value : curve.slew_ps) printf("%.12g,", value);
            printf("\n");
          }
          timing_arc.ceff_drivers.push_back(std::move(curve));
        }
      }
    }
    out.arcs.push_back(timing_arc);
    out.arc_reference_delay_ps.push_back(delay * 1e12);
    ++kept;
  }
  if (profile) {
    arcs_seconds = elapsedSeconds(export_start) - static_seconds - pins_seconds;
  }
  const double tail_begin = profile ? elapsedSeconds(export_start) : 0.0;
  for (int id = 0; id < pin_count; ++id) {
    if (!cache.start_candidate[id]) {
      continue;
    }
    TimingPin& timing_pin = out.pins[id];
    timing_pin.startpoint = true;
    const double arrival = secondsToPs(read_start_arrival(vertices[id]));
    timing_pin.start_arrival_ps = std::isfinite(arrival) ? arrival : -kInf;
  }
  const double arrival_done = profile ? elapsedSeconds(export_start) : 0.0;

  // Net maps (static) and reference loads (dynamic).
  out.nets = cache.nets;
  out.unmapped_terminals = cache.unmapped_terminals;
  for (std::size_t net = 0; net < cache.nets.size(); ++net) {
    if (const sta::Pin* driver = cache.net_driver_pin[net]) {
      int id = -1;
      if (cache_loads) {
        const auto it = cache.vertex_id.find(graph->pinDrvrVertex(driver));
        if (it != cache.vertex_id.end()) id = it->second;
      }
      const Load connected_load = read_load(driver, id);
      out.nets[net].reference_load_ff
          = (static_cast<double>(connected_load[0]) + connected_load[1]) * 1e15;
    }
  }
  const double load_done = profile ? elapsedSeconds(export_start) : 0.0;

  // Layer RC from set_layer_rc (est stores SI per meter) and LEF cut R.
  if (!cache.rc_built) {
    if (ord::OpenRoad* openroad = ord::OpenRoad::openRoad()) {
      est::EstimateParasitics* estimate = openroad->getEstimateParasitics();
      odb::dbTech* tech = openroad->getDb() != nullptr
                              ? openroad->getDb()->getTech()
                              : nullptr;
      if (estimate != nullptr && tech != nullptr) {
        const int levels = tech->getRoutingLayerCount();
        for (int level = 1; level <= levels; ++level) {
          odb::dbTechLayer* layer = tech->findRoutingLayer(level);
          double res = 0.0;
          double cap = 0.0;
          if (layer != nullptr) {
            estimate->layerRC(layer, scene, res, cap);
          }
          // ohm/m -> ohm/um; F/m -> fF/um.
          cache.layer_r.push_back(res * 1e-6);
          cache.layer_c.push_back(cap * 1e15 * 1e-6);
          double cut_r = 0.0;
          double cut_c = 0.0;
          if (layer != nullptr && layer->getUpperLayer() != nullptr) {
            odb::dbTechLayer* cut = layer->getUpperLayer();
            estimate->layerRC(cut, scene, cut_r, cut_c);
            if (cut_r == 0.0) {
              cut_r = cut->getResistance();
            }
          }
          cache.via_r.push_back(cut_r);
          cache.via_c.push_back(cut_c * 1e15);
        }
      }
    }
    cache.rc_built = true;
  }
  out.layer_r_ohm_per_um = cache.layer_r;
  out.layer_c_ff_per_um = cache.layer_c;
  out.via_r_ohm = cache.via_r;
  out.via_c_ff = cache.via_c;

  out.wns_ps = secondsToPs(
      sta::delayAsFloat(sta_->worstSlack(sta::MinMax::max())));
  out.tns_ps = secondsToPs(
      sta::delayAsFloat(sta_->totalNegativeSlack(sta::MinMax::max())));
  if (!bulk_counts)
    out.setup_violations = sta_->endpointViolationCount(sta::MinMax::max());
  out.hold_wns_ps = secondsToPs(
      sta::delayAsFloat(sta_->worstSlack(sta::MinMax::min())));
  if (bulk_counts) {
    // findRequireds already propagated both analyses. Query this immutable
    // reference state once per endpoint, with the native path/scene order.
    for (sta::Vertex* vertex : endpoints)
      if (sta::delayLess(read_slack(vertex, sta::MinMax::min()), 0.0, sta_))
        ++out.hold_violations;
    if (check_bulk_export
        && (out.setup_violations
                != sta_->endpointViolationCount(sta::MinMax::max())
            || out.hold_violations
                != sta_->endpointViolationCount(sta::MinMax::min())))
      throw std::runtime_error("bulk endpoint counts differ from native query");
    std::printf("[reference-bulk-counts] source=%s setup=%d hold=%d checked=%d "
                "scope=current_reference comparison=native_slack_units\n",
                source, out.setup_violations, out.hold_violations,
                check_bulk_export);
  } else {
    out.hold_violations = sta_->endpointViolationCount(sta::MinMax::min());
  }
  out.export_seconds = elapsedSeconds(export_start);
  if (cache_loads)
    std::printf("[reference-load-cache] source=%s hits=%zu misses=%zu checked=%zu "
                "scope=single_export identity=driver_vertex_rise_scene_max\n",
                source, loads.hits(), loads.misses(), load_checked);
  if (bulk_export) {
    std::printf("[reference-bulk-export] source=%s pins=%zu arc_queries=%zu "
                "checked=%d scope=current_reference\n", source,
                bulk_pin_queries, bulk_arc_queries, check_bulk_export);
  }
  if (bulk_arrival_export)
    std::printf("[reference-bulk-arrival] source=%s queries=%zu checked=%d "
                "scope=current_reference generated_clock_filter=native\n",
                source, bulk_arrival_queries, check_bulk_export);
  if (profile) {
    std::printf("[reference-profile-tail] source=%s arrivals_sec=%.6f "
                "loads_sec=%.6f rc_metrics_sec=%.6f\n", source,
                arrival_done - tail_begin, load_done - arrival_done,
                out.export_seconds - load_done);
    std::printf("[reference-profile-export] source=%s graph_reused=%d "
                "pins=%zu arcs=%zu sta_sec=%.6f export_sec=%.6f "
                "static_sec=%.6f pins_sec=%.6f arcs_sec=%.6f tail_sec=%.6f\n",
                source, reused_graph, out.pins.size(), out.arcs.size(),
                out.sta_seconds, out.export_seconds, static_seconds,
                pins_seconds, arcs_seconds,
                out.export_seconds - static_seconds - pins_seconds - arcs_seconds);
    std::fflush(stdout);
  }
  out.valid = true;
  return true;
}

bool F3dgrTimingBridge::injectNetworks(
    const std::vector<::f3dgr::timing::RcNetwork>& networks)
{
  if (sta_ == nullptr) {
    return false;
  }
  sta::Network* network = sta_->network();
  // Distinct parasitics containers and the scenes that use them.
  std::vector<std::pair<sta::Parasitics*, sta::Scene*>> targets;
  std::set<sta::Parasitics*> seen;
  for (sta::Scene* scene : sta_->scenes()) {
    for (const sta::MinMax* min_max :
         {sta::MinMax::max(), sta::MinMax::min()}) {
      sta::Parasitics* parasitics = scene->parasitics(min_max);
      if (parasitics != nullptr && seen.insert(parasitics).second) {
        targets.emplace_back(parasitics, scene);
      }
    }
  }
  if (targets.empty()) {
    return false;
  }
  // TaiWei uses stock OpenSTA. A full refresh must also cover small
  // batches, whose incremental updates would use fuzzy change detection.
  // Only delay propagation is global. RC replacement stays batch-local.
  static const bool force_full = [] {
    const char* e = std::getenv("MYGR_STA_FULL");
    return e != nullptr && std::atoi(e) != 0;
  }();
  static const bool eager_reduce = [] {
    const char* e = std::getenv("MYGR_STA_EAGER_REDUCE");
    return e != nullptr && std::atoi(e) != 0;
  }();
  const bool incremental
      = !force_full && (networks.size() <= 256 || full_done_);
  last_incremental_ = incremental;
  // Top-level ports have no outer net(pin); their internal connection is
  // net(term(pin)). The passive child block contains both ports and cells.
  const auto connectedNet = [network](const sta::Pin* pin) -> const sta::Net* {
    if (!pin) return nullptr;
    if (const auto net = network->net(pin)) return net;
    const auto term = network->term(pin);
    return term ? network->net(term) : nullptr;
  };
  // Validate the complete passive batch before mutating native parasitics.
  // Silent per-side skips could otherwise leave a mix of old and new loads.
  if (passive_hbt_) {
    std::set<const sta::Net*> offered;
    for (const auto& rc : networks) {
      if (rc.net < 0 || rc.net >= static_cast<int>(terminal_pins_.size())
          || rc.net >= static_cast<int>(driver_terminal_.size())
          || rc.node_cap_ff.empty()
          || rc.node_terminal.size() != rc.node_cap_ff.size()
          || rc.node_terminal_net.size() != rc.node_cap_ff.size())
        throw std::invalid_argument("F3DGR passive RC shape/source mismatch");
      const int driver = driver_terminal_[rc.net];
      const auto& source_pins = terminal_pins_[rc.net];
      if (driver < 0 || driver >= static_cast<int>(source_pins.size())
          || source_pins[driver] == nullptr || rc.node_terminal[0] != driver
          || rc.node_terminal_net[0] != rc.net)
        throw std::invalid_argument("F3DGR passive RC missing real source pin");
      const auto net = connectedNet(source_pins[driver]);
      if (net == nullptr || !offered.insert(net).second)
        throw std::invalid_argument("F3DGR passive RC missing/duplicate logical net");
      std::set<const sta::Pin*> attached;
      for (std::size_t v = 0; v < rc.node_cap_ff.size(); ++v) {
        if (!std::isfinite(rc.node_cap_ff[v]) || rc.node_cap_ff[v] < 0.0)
          throw std::invalid_argument("F3DGR passive RC invalid capacitance");
        const int side = rc.node_terminal_net[v], pin = rc.node_terminal[v];
        if (side == -1 && pin == -1) continue;
        if (side < 0 || side >= static_cast<int>(terminal_pins_.size())
            || pin < 0 || pin >= static_cast<int>(terminal_pins_[side].size()))
          throw std::invalid_argument("F3DGR passive RC invalid terminal index");
        const auto p = terminal_pins_[side][pin];
        if (p == nullptr || connectedNet(p) != net || !attached.insert(p).second)
          throw std::invalid_argument("F3DGR passive RC missing/duplicate/cross-net pin");
      }
      std::unique_ptr<sta::NetConnectedPinIterator> pins(network->connectedPinIterator(net));
      while (pins->hasNext())
        if (!attached.count(pins->next()))
          throw std::invalid_argument("F3DGR passive RC omitted a real logical terminal");
      // RC may share a GCell, but the physical graph must still connect every
      // exported node to the true source. Check before any native deletion.
      std::vector<int> parent(rc.node_cap_ff.size());
      std::iota(parent.begin(), parent.end(), 0);
      auto root = [&](int v) {
        while (parent[v] != v) { parent[v] = parent[parent[v]]; v = parent[v]; }
        return v;
      };
      for (const auto& resistor : rc.resistors) {
        if (resistor.a < 0 || resistor.b < 0
            || resistor.a >= static_cast<int>(parent.size())
            || resistor.b >= static_cast<int>(parent.size())
            || !std::isfinite(resistor.ohm) || resistor.ohm < 0.0)
          throw std::invalid_argument("F3DGR passive RC invalid resistor");
        const int a = root(resistor.a), b = root(resistor.b);
        if (a == b) throw std::invalid_argument("F3DGR passive RC cyclic tree");
        parent[a] = b;
      }
      const int source = root(0);
      for (int v = 1; v < static_cast<int>(parent.size()); ++v)
        if (root(v) != source) throw std::invalid_argument("F3DGR passive RC disconnected tree");
    }
  }
  for (const ::f3dgr::timing::RcNetwork& rc : networks) {
    if ((!rc.node_terminal_net.empty() && !passive_hbt_)
        || (passive_hbt_ && rc.node_terminal_net.size() != rc.node_cap_ff.size())) {
      throw std::invalid_argument("F3DGR reference RC/model identity mismatch");
    }
    if (rc.net < 0 || rc.net >= static_cast<int>(terminal_pins_.size())) {
      continue;
    }
    const auto& pins = terminal_pins_[rc.net];
    const int driver = driver_terminal_[rc.net];
    if (driver < 0 || driver >= static_cast<int>(pins.size())
        || pins[driver] == nullptr) {
      continue;
    }
    const sta::Net* sta_net = passive_hbt_ ? connectedNet(pins[driver])
                                          : network->net(pins[driver]);
    if (sta_net == nullptr) {
      continue;
    }
    for (const auto& [parasitics, scene] : targets) {
      parasitics->deleteParasiticNetwork(sta_net);
      sta::Parasitic* parasitic
          = parasitics->makeParasiticNetwork(sta_net, false);
      std::vector<sta::ParasiticNode*> nodes(rc.node_cap_ff.size(), nullptr);
      for (std::size_t node = 0; node < nodes.size(); ++node) {
        const int terminal = node < rc.node_terminal.size()
                                 ? rc.node_terminal[node]
                                 : -1;
        const int pin_net = rc.node_terminal_net.empty() ? rc.net
                                                       : rc.node_terminal_net[node];
        const sta::Pin* mapped = nullptr;
        if (pin_net >= 0 && pin_net < static_cast<int>(terminal_pins_.size())) {
          const auto& side_pins = terminal_pins_[pin_net];
          if (terminal >= 0 && terminal < static_cast<int>(side_pins.size()))
            mapped = side_pins[terminal];
        }
        if (passive_hbt_ && terminal >= 0
            && (mapped == nullptr || connectedNet(mapped) != sta_net)) {
          throw std::invalid_argument("F3DGR passive RC pin is missing or belongs to another logical net");
        }
        if (mapped != nullptr) {
          nodes[node]
              = parasitics->ensureParasiticNode(parasitic, mapped,
                                                network);
        } else {
          nodes[node] = parasitics->ensureParasiticNode(
              parasitic, sta_net, static_cast<int>(node) + 1, network);
        }
        if (rc.node_cap_ff[node] > 0.0) {
          parasitics->incrCap(nodes[node],
                              static_cast<float>(rc.node_cap_ff[node] * 1e-15));
        }
      }
      std::size_t resistor_id = 1;
      for (const auto& resistor : rc.resistors) {
        if (resistor.a < 0 || resistor.b < 0
            || resistor.a >= static_cast<int>(nodes.size())
            || resistor.b >= static_cast<int>(nodes.size())) {
          continue;
        }
        parasitics->makeResistor(parasitic,
                                 resistor_id++,
                                 static_cast<float>(std::max(resistor.ohm, 1e-3)),
                                 nodes[resistor.a],
                                 nodes[resistor.b]);
      }
      if (eager_reduce) {
        sta_->arcDelayCalc()->reduceParasitic(
            parasitic, sta_net, scene, sta::MinMaxAll::all());
      } else {
        // R1.1c (runtime plan): drop the previous route's reduced models;
        // the delay calculator reduces this network on demand
        // (LumpedCapDelayCalc::findParasitic -> reduceToPiElmore, the same
        // reduction) inside its parallel driver loop instead of here,
        // serially per net (profile: reduceToPiElmore 31 pct of a bind).
        parasitics->deleteReducedParasitics(sta_net);
      }
    }
    if (incremental) {
      sta_->delaysInvalidFromFanin(sta_net);
      sta_->delaysInvalidFromFanin(pins[driver]);
    }
  }
  if (!incremental) {
    sta_->delaysInvalid();
    full_done_ = true;
  }
  return true;
}

bool F3dgrTimingBridge::referenceTiming(
    const std::vector<::f3dgr::timing::RcNetwork>& networks,
    ::f3dgr::timing::TimingSnapshot& snapshot)
{
  const bool profile = referenceProfileEnabled();
  const auto started = profile ? std::chrono::steady_clock::now()
                               : std::chrono::steady_clock::time_point{};
  if (!injectNetworks(networks)) {
    return false;
  }
  const double injection_seconds = profile ? elapsedSeconds(started) : 0.0;
  if (!exportSnapshot("route_injected", snapshot)) {
    return false;
  }
  if (!networks.empty()) route_reference_ = true;
  if (profile) {
    // Disjoint phases. export_seconds excludes STA propagation; neither
    // number includes TimingOwner's later adoption/calibration of the snapshot.
    std::printf("[reference-profile] injected_nets=%zu incremental=%d "
                "injection_sec=%.6f sta_sec=%.6f export_sec=%.6f total_sec=%.6f\n",
                networks.size(), last_incremental_, injection_seconds,
                snapshot.sta_seconds, snapshot.export_seconds,
                elapsedSeconds(started));
    std::fflush(stdout);
  }
  // R1.1 self-check (report only): a full update on the same parasitics
  // must reproduce the incremental snapshot bit for bit.
  static const bool check = [] {
    const char* e = std::getenv("MYGR_STA_INCR_CHECK");
    return e != nullptr && std::atoi(e) != 0;
  }();
  const char* thread_check_env = std::getenv("MYGR_REFERENCE_STA_THREADS_CHECK");
  const bool thread_check = thread_check_env && std::atoi(thread_check_env) != 0;
  if (((check && last_incremental_) || thread_check) && full_done_ && !networks.empty()) {
    struct PreserveThreads {
      bool saved = reference_threads_preserved;
      explicit PreserveThreads(bool preserve) { reference_threads_preserved = preserve; }
      ~PreserveThreads() { reference_threads_preserved = saved; }
    } preserve_threads(thread_check);
    ::f3dgr::timing::TimingSnapshot full;
    sta_->delaysInvalid();
    F3dgrExportCache fresh;  // R1.1b: the reference export rebuilds everything
    if (exportSnapshotWith("route_injected_full", full, fresh)) {
      long long pin_mismatch = 0, arc_mismatch = 0;
      const std::size_t pins = std::min(full.pins.size(), snapshot.pins.size());
      for (std::size_t i = 0; i < pins; ++i) {
        const auto& a = snapshot.pins[i];
        const auto& b = full.pins[i];
        const bool same_slack = (std::isnan(a.ref_slack_ps) && std::isnan(b.ref_slack_ps))
                                || a.ref_slack_ps == b.ref_slack_ps;
        if (!same_slack || a.ref_slew_ps != b.ref_slew_ps) {
          ++pin_mismatch;
        }
      }
      const std::size_t arcs = std::min(full.arcs.size(), snapshot.arcs.size());
      for (std::size_t i = 0; i < arcs; ++i) {
        const auto& a = snapshot.arcs[i];
        const auto& b = full.arcs[i];
        const bool same_delay
            = i >= snapshot.arc_reference_delay_ps.size() || i >= full.arc_reference_delay_ps.size()
              || snapshot.arc_reference_delay_ps[i] == full.arc_reference_delay_ps[i];
        if (a.from != b.from || a.to != b.to || a.load_slope_ps_per_ff != b.load_slope_ps_per_ff
            || a.slew_slope != b.slew_slope
            || a.out_slew_load_slope_ps_per_ff != b.out_slew_load_slope_ps_per_ff
            || !sameCeffCurves(a.ceff_drivers, b.ceff_drivers) || !same_delay) {
          ++arc_mismatch;
        }
      }
      for (std::size_t i = 0; i < std::min(full.pin_cap_ff.size(), snapshot.pin_cap_ff.size()); ++i) {
        if (full.pin_cap_ff[i] != snapshot.pin_cap_ff[i]) {
          ++pin_mismatch;
        }
      }
      // R1.1b: every other exported field, bitwise.
      auto same_d = [](double a, double b) {
        return std::memcmp(&a, &b, sizeof(double)) == 0;
      };
      long long other_mismatch = 0;
      for (std::size_t i = 0; i < pins; ++i) {
        const auto& a = snapshot.pins[i];
        const auto& b = full.pins[i];
        if (a.name != b.name || a.startpoint != b.startpoint || a.endpoint != b.endpoint
            || !same_d(a.start_arrival_ps, b.start_arrival_ps) || !same_d(a.slew_lower, b.slew_lower)
            || !same_d(a.slew_upper, b.slew_upper) || !same_d(a.slew_derate, b.slew_derate)) {
          ++other_mismatch;
        }
      }
      for (std::size_t i = 0; i < arcs; ++i) {
        const auto& a = snapshot.arcs[i];
        const auto& b = full.arcs[i];
        if (a.kind != b.kind || a.net != b.net || a.sink != b.sink) {
          ++other_mismatch;
        }
      }
      if (snapshot.nets.size() != full.nets.size()) {
        ++other_mismatch;
      }
      for (std::size_t i = 0; i < std::min(snapshot.nets.size(), full.nets.size()); ++i) {
        const auto& a = snapshot.nets[i];
        const auto& b = full.nets[i];
        if (a.terminal_pin != b.terminal_pin || a.driver_terminal != b.driver_terminal
            || a.clock != b.clock || !same_d(a.reference_load_ff, b.reference_load_ff)) {
          ++other_mismatch;
        }
      }
      if (snapshot.pins.size() != full.pins.size() || snapshot.arcs.size() != full.arcs.size()
          || snapshot.arc_reference_delay_ps.size() != full.arc_reference_delay_ps.size()
          || snapshot.pin_cap_ff.size() != full.pin_cap_ff.size()
          || snapshot.passive_hbt != full.passive_hbt || snapshot.corner != full.corner
          || !same_d(snapshot.period_ps, full.period_ps)
          || !same_d(snapshot.slew_lower, full.slew_lower)
          || !same_d(snapshot.slew_upper, full.slew_upper)
          || !same_d(snapshot.slew_derate, full.slew_derate)
          || snapshot.endpoints != full.endpoints
          || snapshot.constrained_endpoints != full.constrained_endpoints
          || snapshot.unmapped_terminals != full.unmapped_terminals
          || snapshot.skipped_clock_arcs != full.skipped_clock_arcs
          || snapshot.layer_r_ohm_per_um != full.layer_r_ohm_per_um
          || snapshot.layer_c_ff_per_um != full.layer_c_ff_per_um
          || snapshot.via_r_ohm != full.via_r_ohm || snapshot.via_c_ff != full.via_c_ff
          || snapshot.setup_violations != full.setup_violations
          || snapshot.hold_violations != full.hold_violations
          || !same_d(snapshot.hold_wns_ps, full.hold_wns_ps)
          || !same_d(snapshot.wns_ps, full.wns_ps)
          || !same_d(snapshot.tns_ps, full.tns_ps)) {
        ++other_mismatch;
      }
      pin_mismatch += other_mismatch;
      printf("    [sta-export-check] other_mismatch=%lld export_sec=%.3f full_export_sec=%.3f\n",
             other_mismatch, snapshot.export_seconds, full.export_seconds);
      printf("    [%s] nets=%zu pins=%zu/%zu arcs=%zu/%zu pin_mismatch=%lld arc_mismatch=%lld "
             "wns=(%.9f,%.9f) tns=(%.9f,%.9f)\n",
             thread_check ? "sta-threads-check" : "sta-incr-check",
             networks.size(), snapshot.pins.size(), full.pins.size(), snapshot.arcs.size(), full.arcs.size(),
             pin_mismatch, arc_mismatch, snapshot.wns_ps, full.wns_ps, snapshot.tns_ps, full.tns_ps);
      fflush(stdout);
      if (thread_check && (pin_mismatch != 0 || arc_mismatch != 0))
        throw std::runtime_error("F3DGR reference thread-count differential check failed");
    } else if (thread_check) {
      throw std::runtime_error("F3DGR reference thread-count verification export failed");
    }
  }
  return true;
}

}  // namespace grt
