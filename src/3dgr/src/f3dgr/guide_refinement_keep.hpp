#pragma once
#include "guide_refinement_geometry.hpp"
#include "guide_layer_reuse.hpp"

namespace f3dgr::guide_post {
struct BlockPins {
  std::vector<Pin> pins;
  std::vector<Cell> chosen;
  std::vector<std::string> names, instances;
  std::vector<bool> hbt;
  int root = -1;
  std::string reason;
};
inline Pins pinLists(const BlockPins &b, bool include_real = false) {
  Pins out;
  out.reserve(b.pins.size());
  for (const auto &p : b.pins) {
    auto cells = p.cells;
    if (include_real) {
      cells.insert(cells.end(), p.real.begin(), p.real.end());
      std::sort(cells.begin(), cells.end());
      cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
    }
    out.push_back(std::move(cells));
  }
  return out;
}
inline std::vector<double> pinCaps(const BlockPins &b) {
  std::vector<double> out;
  out.reserve(b.pins.size());
  for (const auto &p : b.pins)
    out.push_back(p.cap);
  return out;
}
// Guide preparation/selection may retain another contact on the SAME real
// terminal than the original guide covered. Use the same contact domain for
// connectivity and RC. HBT portal contacts remain exactly those chosen by the
// committed passive family; a new contact is never an invented bond.
inline std::vector<Pin> pinsForGuideReplay(const BlockPins& b) {
  auto pins=b.pins;
  for(size_t k=0;k<pins.size();++k) {
    if(k<b.hbt.size() && b.hbt[k])continue;
    auto& cells=pins[k].cells;
    cells.insert(cells.end(),pins[k].real.begin(),pins[k].real.end());
    std::sort(cells.begin(),cells.end());
    cells.erase(std::unique(cells.begin(),cells.end()),cells.end());
  }
  return pins;
}
struct RepairResult {
  std::vector<Box> boxes;
  std::string tag, reason;
  Score before, after;
  std::pair<double, double> mean_before, mean_after;
  bool changed = false;
  double electrical_before = std::numeric_limits<double>::quiet_NaN();
  double electrical_after = std::numeric_limits<double>::quiet_NaN();
  double endpoint_delta_ps = std::numeric_limits<double>::quiet_NaN();
};
// Delta of the calibrated endpoint objective relative to the unchanged member
// in its complete current family. A caller supplies this only after validating
// that reference; an invalid candidate is rejected, never locally re-scored.
using GuideFiniteCost = std::function<double(const std::vector<Box>&, const std::string&)>;
inline bool preservesPinCells(const std::vector<Box> &before,
                              const std::vector<Box> &after,
                              const BlockPins &pins) {
  auto a = cellsOf(before), b = cellsOf(after);
  for (const auto &p : pins.pins)
    for (const auto *cells : {&p.real, &p.cells})
      for (auto c : *cells)
        if (a.count(c) && !b.count(c))
          return false;
  return true;
}
inline std::pair<std::vector<Box>, std::map<Point, std::set<int>>>
express(Cell root, const std::set<Point> &group, int die) {
  const auto [hL, vL] = layerPair(die, true);
  Point r = xy(root);
  std::vector<Point> done{r}, order(group.begin(), group.end());
  std::vector<Box> boxes;
  std::map<Point, std::set<int>> stacks;
  stacks[r] = {hL, vL, root[2]};
  auto distance = [](Point a, Point b) {
    return std::abs(a[0] - b[0]) + std::abs(a[1] - b[1]);
  };
  std::stable_sort(order.begin(), order.end(), [&](Point a, Point b) {
    return distance(a, r) < distance(b, r);
  });
  for (auto c : order) {
    auto a = *std::min_element(done.begin(), done.end(), [&](Point x, Point y) {
      return distance(x, c) < distance(y, c);
    });
    if (a[0] != c[0])
      boxes.push_back(
          {hL, std::min(a[0], c[0]), a[1], std::max(a[0], c[0]), a[1]});
    if (a[1] != c[1])
      boxes.push_back(
          {vL, c[0], std::min(a[1], c[1]), c[0], std::max(a[1], c[1])});
    for (auto p : {Point{c[0], a[1]}, c, a}) {
      stacks[p].insert(hL);
      stacks[p].insert(vL);
    }
    done.push_back(c);
  }
  return {std::move(boxes), std::move(stacks)};
}

// An express terminal may also be a cut vertex of the old 2D footprint.
// Keep that terminal forbidden to the rest tree, but let the rest bypass it
// within a small halo. The extra graph is an overlay: no full footprint copy.
inline std::optional<Tree2d> sharedExpressHaloTree(
    const Adjacency2d& fp, Point root, const std::set<Point>& sinks,
    const Rc& rc, const std::set<Point>& forbidden, int radius) {
  if (fp.empty() || radius < 1 || radius > 2 || forbidden.count(root))
    return std::nullopt;
  Point lo = fp.begin()->first, hi = lo;
  for (const auto& [p, neighbors] : fp)
    for (int d = 0; d < 2; ++d) {
      lo[d] = std::min(lo[d], p[d]);
      hi[d] = std::max(hi[d], p[d]);
    }
  std::set<Point> halo;
  for (auto p : forbidden)
    for (int dx = -radius; dx <= radius; ++dx)
      for (int dy = -radius; dy <= radius; ++dy) {
        Point q{p[0] + dx, p[1] + dy};
        if (q[0] >= lo[0] && q[0] <= hi[0] && q[1] >= lo[1] &&
            q[1] <= hi[1] && !forbidden.count(q))
          halo.insert(q);
      }
  std::map<Point, double> dist{{root, 0}};
  Tree2d parent{{root, std::nullopt}}, tree;
  using Item = std::pair<double, Point>;
  std::priority_queue<Item, std::vector<Item>, std::greater<Item>> queue;
  queue.push({0, root});
  while (!queue.empty()) {
    auto [d, u] = queue.top();
    queue.pop();
    if (d > dist.at(u)) continue;
    auto relax = [&](Point v) {
      if (forbidden.count(v)) return;
      const double nd = d + (u[1] == v[1] ? rc.rh : rc.rv);
      auto it = dist.find(v);
      if (it == dist.end() || nd < it->second) {
        dist[v] = nd;
        parent[v] = u;
        queue.push({nd, v});
      }
    };
    if (auto row = fp.find(u); row != fp.end())
      for (auto v : row->second) relax(v);
    if (halo.count(u))
      for (auto step : {Point{-1, 0}, Point{0, -1}, Point{0, 1}, Point{1, 0}}) {
        Point v{u[0] + step[0], u[1] + step[1]};
        if (halo.count(v)) relax(v);
      }
  }
  for (auto sink : sinks) {
    if (!parent.count(sink)) return std::nullopt;
    std::optional<Point> at = sink;
    while (at && !tree.count(*at)) {
      tree[*at] = parent.at(*at);
      at = parent.at(*at);
    }
  }
  return tree;
}
inline RepairResult repairKeep(const std::vector<Box> &boxes, BlockPins &pins,
                               int die, const Rc &rc,
                               const ElectricalObjective* electrical = nullptr,
                               const GuideFiniteCost* finite_cost = nullptr,
                               const GuideFiniteCost* layer_alternative = nullptr,
                               bool compete_layer_alternatives = false) {
  RepairResult best;
  // Explicit full competition compares every realization with the same
  // unchanged family. The ordinary winner remains in that finite pool.
  const bool compete = compete_layer_alternatives && finite_cost && layer_alternative;
  const auto [lo, hi] = dieRange(die);
  const auto reach = pinLists(pins);
  const auto caps = pinCaps(pins);
  std::vector<Box> original, keep;
  for (const auto &cs : reach)
    for (auto c : cs)
      keep.push_back({c[2], c[0], c[1], c[0], c[1]});
  if (!kept_rects(boxes, reach, lo, hi, original)) {
    best.reason = "skip_replay";
    return best;
  }
  double cap0 = 0;
  const auto E0 = delayOf(electrical ? boxes : original, reach, caps, pins.root, rc, &cap0, electrical != nullptr);
  const double j0 = electrical ? electrical->value(E0,cap0,pins.pins,pins.root) : 0.0;
  const auto m0 = meanMax(E0, pins.pins, pins.root);
  if (!std::isfinite(m0.first) || !std::isfinite(j0) ||
      !std::isfinite(pinDelay(E0, pins.pins.at(pins.root)))) {
    best.reason = "skip_replay";
    return best;
  }
  for (size_t k = 0; k < pins.pins.size(); ++k)
    for (auto c : pins.pins[k].cells)
      if (E0.count(c)) {
        pins.chosen[k] = c;
        break;
      }
  const auto base = score(E0, E0, pins.pins, pins.root);
  const auto root = xy(pins.chosen[pins.root]);
  const auto [hL, vL] = layerPair(die);
  std::optional<GuideLayerReuse> reuse;
  if (enabled("MYGR_GUIDE_KEEP_REUSE_LAYERS")) reuse.emplace(boxes);
  auto emit = [&](const Tree2d& tree, const std::vector<Cell>& contacts) {
    return reuse ? reuse->emit(tree,contacts,hL,vL) : emitTree(tree,contacts,hL,vL);
  };
  std::set<Point> sinks;
  Weights2d cap, weights;
  double worst = std::numeric_limits<double>::infinity();
  for (const auto &p : pins.pins)
    if (std::isfinite(p.slack))
      worst = std::min(worst, p.slack);
  for (size_t k = 0; k < pins.pins.size(); ++k)
    if (int(k) != pins.root) {
      auto p = xy(pins.chosen[k]);
      sinks.insert(p);
      cap[p] += pins.pins[k].cap;
      if (electrical)
        weights[p] += electrical->pin_weight[k];
      else if (std::isfinite(pins.pins[k].slack) && worst < 0)
        weights[p] += std::max(0.0, -pins.pins[k].slack) / -worst;
    }
  const double wire0 = wireLength(original);
  auto judge = [&](std::vector<Box> bx, const std::string &tag,
                   double private_wire = 0) {
    append(bx, keep);
    // Score the actual published geometry, including its pin contacts. With
    // a finite objective, a later coalesce must not change the chosen RC tree.
    if (finite_cost) {
      bx=coalesce(bx);
      if (!preservesPinCells(boxes,bx,pins)) return;
    }
    std::vector<Box> retained;
    if (!kept_rects(bx, reach, lo, hi, retained) ||
        wireLength(retained) > wire0 + private_wire)
      return;
    double cap1 = 0;
    const auto e = delayOf(electrical ? bx : retained, reach, caps, pins.root, rc, &cap1, electrical != nullptr);
    const double j1 = electrical ? electrical->value(e,cap1,pins.pins,pins.root) : 0.0;
    const auto s = score(E0, e, pins.pins, pins.root);
    const auto m = meanMax(e, pins.pins, pins.root);
    const double endpoint_delta = finite_cost ? (*finite_cost)(bx,tag)
        : std::numeric_limits<double>::quiet_NaN();
    const bool gain = finite_cost ? std::isfinite(endpoint_delta) && endpoint_delta < 0
        : electrical ? std::isfinite(j1) && j1 < j0
        : s.valid && s.loss > base.loss + 1e-6 &&
          s.wns >= base.wns - 1e-6 && m.first <= m0.first * 0.975 && m.second <= m0.second;
    if (!std::isfinite(m.first) || !gain)
      return;
    if (!best.changed || (finite_cost ? endpoint_delta < best.endpoint_delta_ps
        : electrical ? j1 < best.electrical_after : s.loss > best.after.loss)) {
      best.boxes = std::move(bx);
      best.tag = tag;
      best.before = base;
      best.after = s;
      best.mean_before = m0;
      best.mean_after = m;
      best.changed = true;
      best.electrical_before = j0;
      best.electrical_after = j1;
      best.endpoint_delta_ps = endpoint_delta;
    }
  };
  struct LayerCandidate {std::vector<Box> boxes;std::string tag;double private_wire;};
  std::vector<LayerCandidate> layer_candidates;
  auto offer = [&](const Tree2d& tree, const std::vector<Cell>& contacts,
                   const std::string& tag, const std::vector<Box>& extra = {},
                   double private_wire = 0) {
    auto bx=emit(tree,contacts);append(bx,extra);judge(std::move(bx),tag,private_wire);
    if(layer_alternative && reuse) {
      auto legacy=emitTree(tree,contacts,hL,vL);append(legacy,extra);
      layer_candidates.push_back({std::move(legacy),"layer_pair_"+tag,private_wire});
    }
  };
  auto fk = shortestTree(footprint(original), root, sinks, rc);
  if (fk)
    offer(*fk, pins.chosen, "F");
  auto fp = bridgedFootprint(boxes, lo, hi);
  auto tree = shortestTree(fp, root, sinks, rc);
  if (tree) {
    offer(*tree, pins.chosen, "T");
    auto direct = shortestTree(footprint(boxes), root, sinks, rc);
    if (direct)
      offer(*direct, pins.chosen, "T0");
    if (pins.pins.size() >= 30) {
      prune(*tree, root, sinks);
      auto improved = localSearch(*tree, root, cap, weights, rc);
      offer(improved, pins.chosen, "PL");
      std::vector<std::pair<double, int>> critical;
      std::map<Point, std::vector<int>> by_point;
      for (size_t k = 0; k < pins.pins.size(); ++k)
        if (int(k) != pins.root) {
          by_point[xy(pins.chosen[k])].push_back(k);
          if (std::isfinite(pins.pins[k].slack))
            critical.push_back({pins.pins[k].slack, int(k)});
        }
      std::sort(critical.begin(), critical.end());
      struct BlockedExpress {
        std::set<Point> group, rest;
        std::vector<Cell> rest_cells;
        std::string tag;
      };
      std::vector<BlockedExpress> blocked_express;
      const bool shared_halo = layer_alternative && reuse &&
          enabled("MYGR_GUIDE_SHARED_X_HALO");
      for (int count : {1, 2, 4, 8}) {
        if (count > int(critical.size()))
          break;
        std::set<Point> group, rest;
        for (int i = 0; i < count; ++i) {
          auto p = xy(pins.chosen[critical[i].second]);
          group.insert(p);
          for (int d : {1, -1})
            for (int j = d; by_point.count(Point{p[0], p[1] + j}); j += d)
              group.insert({p[0], p[1] + j});
        }
        group.erase(root);
        std::vector<Cell> rest_cells;
        for (size_t k = 0; k < pins.pins.size(); ++k)
          if (int(k) == pins.root || !group.count(xy(pins.chosen[k]))) {
            rest_cells.push_back(pins.chosen[k]);
            if (xy(pins.chosen[k]) != root)
              rest.insert(xy(pins.chosen[k]));
          }
        auto next = shortestTree(fp, root, rest, rc, group);
        if (!next) {
          if (shared_halo)
            blocked_express.push_back({std::move(group), std::move(rest),
                                       std::move(rest_cells),
                                       "X" + std::to_string(count)});
          continue;
        }
        auto [private_boxes, stacks] =
            express(pins.chosen[pins.root], group, die);
        auto extra=private_boxes;
        for (auto &[p, ls] : stacks) {
          if (group.count(p))
            ls.insert(pins.chosen[by_point.at(p).front()][2]);
          append(extra, stack(p, *ls.begin(), *ls.rbegin()));
        }
        offer(*next, rest_cells, "X" + std::to_string(count), extra,
              wireLength(private_boxes));
      }
      // Ordinary KEEP has completed before any halo work. By default extra
      // candidates join only a stalled shared-net pool. Explicit competition
      // retains its finite winner while comparing the same bounded halo pool.
      if (!best.changed || compete)
        for (const auto& blocked : blocked_express) {
          auto [private_boxes, stacks] =
              express(pins.chosen[pins.root], blocked.group, die);
          auto extra = private_boxes;
          for (auto& [p, ls] : stacks) {
            if (blocked.group.count(p))
              ls.insert(pins.chosen[by_point.at(p).front()][2]);
            append(extra, stack(p, *ls.begin(), *ls.rbegin()));
          }
          for (int radius : {1, 2}) {
            auto next = sharedExpressHaloTree(fp, root, blocked.rest, rc,
                                             blocked.group, radius);
            if (!next) continue;
            auto bx = emitTree(*next, blocked.rest_cells, hL, vL);
            append(bx, extra);
            layer_candidates.push_back({std::move(bx),
                "layer_pair_" + blocked.tag + "_H" + std::to_string(radius),
                wireLength(private_boxes)});
          }
        }
    }
  }
  if (!best.changed || compete) {
    // Reuse the already generated 2D trees. A stalled, feature-selected net
    // (or explicit full competition) considers historical layer pairs. The local proxy
    // cannot rank shared endpoint responses reliably: compare all legal
    // proposals against the same full-family reference, including the incumbent.
    // The caller reuses the reference and scores identical geometry only once.
    RepairResult alternative;
    std::vector<Box> selected_retained;
    double delta=best.changed?best.endpoint_delta_ps:0;
    for(auto& candidate:layer_candidates) {
      append(candidate.boxes,keep);
      auto bx=coalesce(candidate.boxes);
      if(!preservesPinCells(boxes,bx,pins)) continue;
      std::vector<Box> retained;
      if(!kept_rects(bx,reach,lo,hi,retained) ||
         wireLength(retained)>wire0+candidate.private_wire) continue;
      const double value=(*layer_alternative)(bx,candidate.tag);
      if(!std::isfinite(value) || !(value<delta)) continue;
      delta=value;alternative.boxes=std::move(bx);alternative.tag=candidate.tag;
      selected_retained=std::move(retained);
    }
    if(!alternative.boxes.empty()) {
      // Local RC is diagnostic here; compute it only for the selected tree.
      double cap1=0;
      const auto e=delayOf(electrical?alternative.boxes:selected_retained,reach,caps,
                           pins.root,rc,&cap1,electrical!=nullptr);
      alternative.before=base;alternative.after=score(E0,e,pins.pins,pins.root);
      alternative.mean_before=m0;alternative.mean_after=meanMax(e,pins.pins,pins.root);
      alternative.electrical_before=j0;
      if(electrical) alternative.electrical_after=electrical->value(e,cap1,pins.pins,pins.root);
      alternative.endpoint_delta_ps=delta;
      alternative.changed=true;return alternative;
    }
    if (!best.changed) {
      best.reason = "not_improved";
      return best;
    }
  }
  if (finite_cost) return best; // Already coalesced, pin-checked and fully scored.
  auto final = coalesce(best.boxes);
  if (!preservesPinCells(boxes, final, pins)) {
    best.changed = false;
    best.reason = "reverted_lost_pin";
    return best;
  }
  std::vector<Box> retained;
  if (!kept_rects(final, reach, lo, hi, retained)) {
    best.changed = false;
    best.reason = "reverted_replay";
    return best;
  }
  double final_cap = 0;
  const auto final_delays = delayOf(electrical ? final : retained, reach, caps, pins.root, rc, &final_cap, electrical != nullptr);
  auto m = meanMax(final_delays, pins.pins, pins.root);
  const double final_j = electrical ? electrical->value(final_delays,final_cap,pins.pins,pins.root) : 0.0;
  if (!std::isfinite(m.first) || (electrical ? !std::isfinite(final_j) || final_j >= j0
      : m.first > m0.first * 0.975 || m.second > m0.second)) {
    best.changed = false;
    best.reason = "reverted_replay";
    return best;
  }
  best.boxes = std::move(final);
  best.mean_after = m;
  if (electrical) best.electrical_after = final_j;
  return best;
}
} // namespace f3dgr::guide_post
