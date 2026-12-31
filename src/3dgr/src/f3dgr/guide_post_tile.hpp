#pragma once
#include "guide_post_core.hpp"
#include <unordered_set>
namespace f3dgr::guide_post {
using Point = std::array<int, 2>;
struct PointHash {
    size_t operator()(Point c) const { return (size_t(uint32_t(c[0])) << 32) ^ uint32_t(c[1]); }
};
using Owners = std::unordered_map<Point, int, PointHash>;
using PointSet = std::unordered_set<Point, PointHash>;
struct LowTiles {
    std::map<int, Owners> own;
    Owners lab;
    PointSet m1, usable;
    std::unordered_map<Point, double, PointHash> cap;
    std::map<int, std::vector<std::vector<Point>>> pil;
    int pL, sL, wL;
    double rx, ry;
    bool suppress;
    bool ok(int L, Point c, int tile) const {
        const auto &same = own.at(L);
        const auto &other = own.at(L == sL ? wL : sL);
        auto it = other.find(c);
        if (it != other.end() && it->second != tile)
            return false;
        it = same.find(c);
        if (it != same.end() && it->second != tile)
            return false;
        for (int dx : {-1, 0, 1})
            for (int dy : {-1, 0, 1})
                if (dx || dy) {
                    Point e{c[0] + dx, c[1] + dy};
                    it = same.find(e);
                    if (it != same.end() && it->second != tile) {
                        if (suppress && L == sL && dy == 0 && m1.count(c) && m1.count(e))
                            continue;
                        return false;
                    }
                }
        return true;
    }
    std::pair<std::vector<Box>, int> route(int tile) {
        const auto &pl = pil.at(tile);
        std::vector<Point> cells;
        std::unordered_map<Point, int, PointHash> pillar;
        for (int i = 0; i < int(pl.size()); ++i)
            for (auto c : pl[i]) {
                cells.push_back(c);
                pillar[c] = i;
            }
        auto weight = [&](Point c) {
            auto it = cap.find(c);
            return (it == cap.end() ? 0.0 : it->second) + 1e-3;
        };
        double w = 0.0, cx = 0.0, cy = 0.0;
        for (auto c : cells)
            w += weight(c);
        for (auto c : cells)
            cx += weight(c) * c[0];
        for (auto c : cells)
            cy += weight(c) * c[1];
        cx /= w;
        cy /= w;
        Point start = cells[0];
        double best = std::abs(start[0] - cx) + std::abs(start[1] - cy);
        int xl = start[0], xh = xl, yl = start[1], yh = yl;
        for (auto c : cells) {
            double d = std::abs(c[0] - cx) + std::abs(c[1] - cy);
            if (d < best) {
                best = d;
                start = c;
            }
            xl = std::min(xl, c[0]);
            xh = std::max(xh, c[0]);
            yl = std::min(yl, c[1]);
            yh = std::max(yh, c[1]);
        }
        xl -= 2;
        xh += 2;
        yl -= 2;
        yh += 2;
        PointSet tree(pl[pillar[start]].begin(), pl[pillar[start]].end());
        std::set<Point> todo(cells.begin(), cells.end());
        for (auto c : tree)
            todo.erase(c);
        struct Move {
            int dx, dy, L;
            double r;
        };
        int hL = horizontal(wL) ? wL : sL, vL = horizontal(wL) ? sL : wL;
        std::array<Move, 4> moves = {Move{1, 0, hL, rx}, Move{-1, 0, hL, rx}, Move{0, 1, vL, ry},
                                     Move{0, -1, vL, ry}};
        std::vector<Box> boxes;
        int orphans = 0;
        while (!todo.empty()) {
            std::unordered_map<Point, double, PointHash> dist;
            std::unordered_map<Point, std::pair<Point, int>, PointHash> parent;
            using Item = std::tuple<double, int, int>;
            std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap;
            for (auto c : tree) {
                dist[c] = 0.0;
                parent[c] = {c, -1};
                heap.emplace(0.0, c[0], c[1]);
            }
            bool found = false;
            Point hit;
            while (!heap.empty()) {
                auto [d, x, y] = heap.top();
                heap.pop();
                Point u{x, y};
                if (d > dist.at(u))
                    continue;
                if (todo.count(u)) {
                    found = true;
                    hit = u;
                    break;
                }
                for (auto move : moves) {
                    Point v{x + move.dx, y + move.dy};
                    if (v[0] < xl || v[0] > xh || v[1] < yl || v[1] > yh ||
                        (!usable.count(v) && !lab.count(v)))
                        continue;
                    if (!ok(move.L, v, tile) || !ok(move.L, u, tile))
                        continue;
                    double nd = d + move.r;
                    auto it = dist.find(v);
                    if (nd < (it == dist.end() ? 1e18 : it->second) - 1e-9) {
                        dist[v] = nd;
                        parent[v] = {u, move.L};
                        heap.emplace(nd, v[0], v[1]);
                    }
                }
            }
            if (!found) {
                ++orphans;
                for (auto c : pl[pillar.at(*todo.begin())])
                    todo.erase(c);
                continue;
            }
            Point u = hit;
            while (parent.at(u).second >= 0) {
                auto [p, L] = parent.at(u);
                own[L][u] = tile;
                own[L][p] = tile;
                boxes.push_back({L, std::min(u[0], p[0]), std::min(u[1], p[1]),
                                 std::max(u[0], p[0]), std::max(u[1], p[1])});
                tree.insert(u);
                todo.erase(u);
                u = p;
            }
            for (auto c : pl[pillar.at(hit)]) {
                tree.insert(c);
                todo.erase(c);
            }
        }
        return {std::move(boxes), orphans};
    }
};
} // namespace f3dgr::guide_post
