#pragma once

#include "guide_post_ta.hpp"
#include "guide_post_tile.hpp"
#include "guide_refinement_types.hpp"
#include <cstdlib>
#include <numeric>
#include <optional>
#include <stdexcept>

namespace f3dgr::guide_post {
inline int envInt(const char *name, int fallback) {
  const char *s = std::getenv(name);
  return s ? std::stoi(s) : fallback;
}
inline double envDouble(const char *name, double fallback) {
  const char *s = std::getenv(name);
  return s ? std::stod(s) : fallback;
}
inline bool enabled(const char *name) { return envInt(name, 0) != 0; }
inline Point xy(Cell c) { return {c[0], c[1]}; }
inline std::pair<int, int> dieRange(int die) {
  return die ? std::pair{22, 40} : std::pair{2, 20};
}
inline bool boxLess(const Box &a, const Box &b) {
  return std::tie(a.x1, a.y1, a.x2, a.y2, a.L) <
         std::tie(b.x1, b.y1, b.x2, b.y2, b.L);
}
inline bool boxEqual(const Box &a, const Box &b) {
  return !boxLess(a, b) && !boxLess(b, a);
}
inline void uniqueBoxes(std::vector<Box> &a) {
  std::sort(a.begin(), a.end(), boxLess);
  a.erase(std::unique(a.begin(), a.end(), boxEqual), a.end());
}
inline void append(std::vector<Box> &a, const std::vector<Box> &b) {
  a.insert(a.end(), b.begin(), b.end());
}
inline std::vector<Box> stack(Point p, int a, int b) {
  std::vector<Box> out;
  for (int L = std::min(a, b); L <= std::max(a, b); L += 2)
    out.push_back({L, p[0], p[1], p[0], p[1]});
  return out;
}
inline std::vector<Box> coalesce(const std::vector<Box> &boxes) {
  using Key = std::pair<int, int>;
  std::map<Key, std::vector<std::pair<int, int>>> runs;
  std::vector<Box> points, out;
  for (auto b : boxes) {
    if (b.x1 == b.x2 && b.y1 == b.y2)
      points.push_back(b);
    else if (horizontal(b.L))
      runs[{b.L, b.y1}].push_back({b.x1, b.x2});
    else
      runs[{b.L, b.x1}].push_back({b.y1, b.y2});
  }
  for (auto &[key, iv] : runs) {
    std::sort(iv.begin(), iv.end());
    auto [a, b] = iv.front();
    auto emit = [&] {
      const auto [L, t] = key;
      out.push_back(horizontal(L) ? Box{L, a, t, b, t} : Box{L, t, a, t, b});
    };
    for (size_t i = 1; i < iv.size(); ++i) {
      const auto [u, v] = iv[i];
      if (u <= b)
        b = std::max(b, v);
      else {
        emit();
        a = u;
        b = v;
      }
    }
    emit();
  }
  for (auto p : points) {
    const bool h = horizontal(p.L);
    const int t = h ? p.y1 : p.x1, u = h ? p.x1 : p.y1;
    const auto it = runs.find({p.L, t});
    bool covered = false;
    if (it != runs.end())
      for (auto [a, b] : it->second)
        covered |= a <= u && u <= b;
    if (!covered)
      out.push_back(p);
  }
  uniqueBoxes(out);
  return out;
}
using Adjacency2d = std::map<Point, std::set<Point>>;
using Tree2d = std::map<Point, std::optional<Point>>;
using Weights2d = std::map<Point, double>;
inline Adjacency2d footprint(const std::vector<Box> &boxes) {
  Adjacency2d fp;
  for (auto b : boxes)
    for (int x = b.x1; x <= b.x2; ++x)
      for (int y = b.y1; y <= b.y2; ++y) {
        Point p{x, y};
        fp[p];
        if (horizontal(b.L) && x < b.x2) {
          Point q{x + 1, y};
          fp[p].insert(q);
          fp[q].insert(p);
        }
        if (!horizontal(b.L) && y < b.y2) {
          Point q{x, y + 1};
          fp[p].insert(q);
          fp[q].insert(p);
        }
      }
  return fp;
}
inline Adjacency2d bridgedFootprint(const std::vector<Box> &boxes, int lo,
                                    int hi) {
  auto iv = timing::prepareDrtGuideIntervals(boxes, lo, hi);
  std::vector<Box> out;
  for (const auto &[L, tracks] : iv)
    for (const auto &[t, row] : tracks)
      for (auto [a, b] : row.iv)
        out.push_back(horizontal(L) ? Box{L, a, t, b, t} : Box{L, t, a, t, b});
  return footprint(out);
}
inline std::optional<Tree2d>
shortestTree(const Adjacency2d &fp, Point root, const std::set<Point> &sinks,
             const Rc &rc, const std::set<Point> &forbidden = {}) {
  std::map<Point, double> dist{{root, 0}};
  Tree2d parent{{root, std::nullopt}}, tree;
  using Item = std::pair<double, Point>;
  std::priority_queue<Item, std::vector<Item>, std::greater<Item>> queue;
  queue.push({0, root});
  while (!queue.empty()) {
    auto [d, u] = queue.top();
    queue.pop();
    if (d > dist.at(u))
      continue;
    auto row = fp.find(u);
    if (row == fp.end())
      continue;
    for (auto v : row->second) {
      if (forbidden.count(v))
        continue;
      double nd = d + (u[1] == v[1] ? rc.rh : rc.rv);
      auto it = dist.find(v);
      if (it == dist.end() || nd < it->second) {
        dist[v] = nd;
        parent[v] = u;
        queue.push({nd, v});
      }
    }
  }
  for (auto s : sinks) {
    if (!parent.count(s))
      return std::nullopt;
    std::optional<Point> u = s;
    while (u && !tree.count(*u)) {
      tree[*u] = parent.at(*u);
      u = parent.at(*u);
    }
  }
  return tree;
}
inline void prune(Tree2d &tree, Point root, const std::set<Point> &sinks) {
  for (;;) {
    std::map<Point, int> children;
    for (const auto &[u, p] : tree)
      if (p)
        ++children[*p];
    std::vector<Point> dead;
    for (const auto &[u, p] : tree)
      if (u != root && !sinks.count(u) && !children[u])
        dead.push_back(u);
    if (dead.empty())
      return;
    for (auto u : dead)
      tree.erase(u);
  }
}
inline double getWeight(const Weights2d &w, Point p) {
  auto it = w.find(p);
  return it == w.end() ? 0.0 : it->second;
}
inline double treeCost(const Tree2d &tree, Point root, const Weights2d &caps,
                       const Weights2d &weights, const Rc &rc) {
  if (!tree.count(root))
    return std::numeric_limits<double>::infinity();
  std::map<Point, std::vector<Point>> children;
  for (const auto &[u, p] : tree)
    if (p)
      children[*p].push_back(u);
  std::vector<Point> order{root};
  for (size_t i = 0; i < order.size(); ++i) {
    const auto &row = children[order[i]];
    order.insert(order.end(), row.begin(), row.end());
    if (order.size() > tree.size())
      return std::numeric_limits<double>::infinity();
  }
  if (order.size() != tree.size())
    return std::numeric_limits<double>::infinity();
  std::map<Point, double> sub, delay;
  for (auto it = order.rbegin(); it != order.rend(); ++it) {
    auto u = *it;
    double c = getWeight(caps, u);
    for (auto v : children[u])
      c += sub[v] + (v[1] == u[1] ? rc.ch : rc.cv) * rc.um;
    sub[u] = c;
  }
  double total = 0;
  for (size_t i = 1; i < order.size(); ++i) {
    auto u = order[i], p = *tree.at(u);
    bool h = u[1] == p[1];
    double r = (h ? rc.rh : rc.rv) * rc.um, c = (h ? rc.ch : rc.cv) * rc.um;
    auto gp = tree.at(p);
    if (gp && (((*gp)[1] == p[1]) != h))
      r += rc.via;
    delay[u] = delay[p] + 1e-3 * r * (c / 2 + sub[u]);
    total += delay[u] * getWeight(weights, u);
  }
  return total;
}
inline Tree2d localSearch(Tree2d tree, Point root, const Weights2d &caps,
                          const Weights2d &weights, const Rc &rc) {
  std::set<Point> sinks;
  for (auto [p, c] : caps)
    sinks.insert(p);
  double current = treeCost(tree, root, caps, weights, rc);
  for (int round = 0; round < 3; ++round) {
    int moved = 0;
    std::map<Point, std::vector<Point>> children;
    for (auto [u, p] : tree)
      if (p)
        children[*p].push_back(u);
    for (auto &[u, parent] : tree) {
      if (u == root)
        continue;
      std::set<Point> sub{u};
      std::vector<Point> todo{u};
      while (!todo.empty()) {
        auto p = todo.back();
        todo.pop_back();
        for (auto v : children[p])
          if (sub.insert(v).second)
            todo.push_back(v);
      }
      std::optional<Point> best;
      double value = current;
      for (Point delta :
           {Point{1, 0}, Point{-1, 0}, Point{0, 1}, Point{0, -1}}) {
        Point p{u[0] + delta[0], u[1] + delta[1]};
        if (!tree.count(p) || sub.count(p) || parent == p)
          continue;
        auto old = parent;
        parent = p;
        double cost = treeCost(tree, root, caps, weights, rc);
        parent = old;
        if (cost < current - 1e-6 && (!best || cost < value)) {
          best = p;
          value = cost;
        }
      }
      if (best) {
        auto &row = children[*parent];
        row.erase(std::find(row.begin(), row.end(), u));
        parent = *best;
        children[*best].push_back(u);
        current = value;
        ++moved;
      }
    }
    auto before = tree.size();
    prune(tree, root, sinks);
    if (tree.size() != before)
      current = treeCost(tree, root, caps, weights, rc);
    if (!moved)
      break;
  }
  return tree;
}
inline std::vector<Box>
emitTree(const Tree2d &tree, const std::vector<Cell> &pins, int hL, int vL) {
  std::vector<Box> out;
  std::map<Point, std::set<int>> touch;
  for (const auto &[a, parent] : tree)
    if (parent) {
      auto b = *parent;
      int L = a[1] == b[1] ? hL : vL;
      out.push_back({L, std::min(a[0], b[0]), std::min(a[1], b[1]),
                     std::max(a[0], b[0]), std::max(a[1], b[1])});
      touch[a].insert(L);
      touch[b].insert(L);
    }
  for (auto p : pins)
    touch[xy(p)].insert(p[2]);
  for (const auto &[p, layers] : touch)
    append(out, stack(p, *layers.begin(), *layers.rbegin()));
  return out;
}
inline std::pair<int, int> layerPair(int die, bool express = false) {
  auto k = [&](int n) { return die ? 38 - 2 * n : 2 + 2 * n; };
  int a = k(express ? 4 : 1), b = k(express ? 5 : 2);
  return horizontal(a) ? std::pair{a, b} : std::pair{b, a};
}
struct Score {
  double loss = 0, wns = 0, tns = 0;
  bool valid = true;
};
inline Score score(const Delays &before, const Delays &now,
                   const std::vector<Pin> &pins, int root) {
  Score s;
  int count = 0;
  for (int k = 0; k < int(pins.size()); ++k)
    if (k != root && std::isfinite(pins[k].slack)) {
      double a = pinDelay(before, pins[k]), b = pinDelay(now, pins[k]);
      if (!std::isfinite(a) || !std::isfinite(b)) {
        s.valid = false;
        return s;
      }
      double slack = pins[k].slack - (b - a);
      if (slack < 0) {
        s.tns += slack;
        s.wns = std::min(s.wns, slack);
        ++count;
      }
    }
  s.loss = s.tns + count * s.wns;
  return s;
}
} // namespace f3dgr::guide_post
