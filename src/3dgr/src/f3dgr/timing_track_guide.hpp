#pragma once

// MYGR_TA_GUIDE: derive guide edits from the CoreFlow track plan (Eq. 3).
// The guide is written later by OpenROAD (write_guides in
// run_f3dgr_in_memory.tcl), so run() only writes a sidecar plan of "runs";
// contest/scripts/ta_guide_apply.py applies it to route.guide, verifies
// per-net connectivity and reverts nets that would disconnect.
// Notes: runs/mls/exp/notes/struct_ta_guide.md.  Units: absolute DBU, layers are
// problem.layers indices (name = OpenROAD guide layer name).  The plan keeps
// each trunk on its routed layer and only picks a track, so a run is the
// INTERIOR GCells of a trunk (end GCells keep full boxes) that nothing else in
// the net touches; its full-cell guide is replaced by a +-win-track window
// around the planned track.  Trunks whose planned track lies outside the routed
// GCell row/column are skipped (they would leave the guide disconnected).
#include "guide_write_context.hpp"
#include "timing_track_adapter.hpp"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <sstream>

namespace f3dgr::track_plan::guide_writeback {

struct Run {
    std::string net, layer_name;
    bool horizontal = true;
    long long along_lo = 0, along_hi = 0;  // run of full GCells along the trunk
    long long cell_lo = 0, cell_hi = 0;    // routed GCell row/column (perpendicular)
    long long win_lo = 0, win_hi = 0;      // planned track window (perpendicular)
};
struct Stats {
    long long segments = 0;        // plan trunk assignments considered
    long long relayered = 0;       // assignment.layer != routed trunk layer (0 by construction)
    long long runs = 0, trunks_narrowed = 0, cells_narrowed = 0;
    long long cells_shared = 0;    // interior cell used by something else: left alone
    long long no_interior = 0;     // trunk has no interior GCell
    long long no_match = 0;        // trunk end not on a GCell center / unknown layer or net
    long long outside_cell = 0;    // planned track left its GCell row/column: trunk skipped
    long long moved_runs = 0;      // MYGR_TA_CF2 only: runs of trunks whose planned track != routed GCell-centre coordinate
    long long cong_skipped = 0;    // MYGR_TA_CF2_R2 only: interior cells left full because the GRT edge is congested
    long long panel_moves = 0;     // MYGR_TA_PANEL only: trunks moved whole to the adjacent GCell row/column
    long long panel_refused = 0;   // MYGR_TA_PANEL only: relaxed trunk with no clean U connector to the new row
};

// Recovery/removal check pin (MYGR_TA_PANEL data-path rank). Same rule and env as TimingOwner::asyncEndpoint: the
// Liberty port name decides, default RN,SN [M Nangate45 clear/preset pins of DFFR/DFFS].
inline bool asyncSinkName(const std::string& pin_name) {
    static const std::vector<std::string> names = [] {
        const char* e = std::getenv("MYGR_ASYNC_PINS");
        std::istringstream in(e != nullptr ? e : "RN,SN");
        std::vector<std::string> v;
        for (std::string x; std::getline(in, x, ',');) if (!x.empty()) v.push_back(x);
        return v;
    }();
    const std::size_t at = pin_name.find_last_of("/:");
    const std::string port = at == std::string::npos ? pin_name : pin_name.substr(at + 1);
    return std::find(names.begin(), names.end(), port) != names.end();
}

// Cell usage of one solution net: bit 1 horizontal wire, 2 vertical wire,
// 4 via, 8 terminal/HBT/degenerate; multi = touched by more than one subnet.
struct CellUse { int mask = 0; int subnet = -1; bool multi = false; };
using CellMap = std::map<std::tuple<int,int,int>, CellUse>; // zero-based layer, gx, gy

inline CellMap cellUsage(const api::NetSolution& net) {
    CellMap cells;
    for (int s = 0; s < static_cast<int>(net.subnets.size()); ++s) {
        const auto& sub = net.subnets[s];
        auto mark = [&](int layer1, int x, int y, int bit) {
            auto& use = cells[{layer1 - 1, x, y}];
            use.mask |= bit;
            if (use.subnet < 0) use.subnet = s; else if (use.subnet != s) use.multi = true;
        };
        for (const auto& t : sub.terminals) mark(t.access.layer, t.access.x, t.access.y, 8);
        for (const auto& h : net.hbts) for (const auto& p : {h.lower, h.upper}) mark(p.layer, p.x, p.y, 8);
        for (const auto& seg : sub.segments) {
            const auto a = seg.begin, b = seg.end;
            if (a.layer != b.layer) {
                const int lo = std::min(a.layer, b.layer), hi = std::max(a.layer, b.layer);
                for (int l = lo; l <= hi; ++l) mark(l, a.x, a.y, 4);
                if (a.x != b.x || a.y != b.y) mark(a.layer, b.x, b.y, 8); // non-axis: be safe
            } else if (a.x != b.x) {
                for (int x = std::min(a.x, b.x); x <= std::max(a.x, b.x); ++x) mark(a.layer, x, a.y, 1);
            } else if (a.y != b.y) {
                for (int y = std::min(a.y, b.y); y <= std::max(a.y, b.y); ++y) mark(a.layer, a.x, y, 2);
            } else mark(a.layer, a.x, a.y, 8);
        }
    }
    return cells;
}

inline int indexOf(const std::vector<int>& centers, int value) {
    const auto it = std::lower_bound(centers.begin(), centers.end(), value);
    return it != centers.end() && *it == value ? static_cast<int>(it - centers.begin()) : -1;
}

// Nearest track spacing around `track` (one pitch), 0 when unknown.
inline int pitchAt(const std::vector<int>& tracks, int track) {
    if (tracks.size() < 2) return 0;
    const auto it = std::lower_bound(tracks.begin(), tracks.end(), track);
    int best = 0;
    if (it != tracks.end() && it + 1 != tracks.end()) best = *(it + 1) - *it;
    if (it != tracks.begin()) {
        const int below = *it == track ? (*it - *(it - 1)) : (track - *(it - 1));
        best = best == 0 ? below : std::min(best, below);
    }
    return best > 0 ? best : 0;
}

// Runs of the plan; `ctx` carries the GCell geometry and guide layer names.
inline std::vector<Run> collectRuns(const PlanningBundle& bundle, const Result& planned,
                                    const api::Solution& solution,
                                    const f3dgr::GuideWriteContext& ctx, int win, Stats& stats,
                                    bool cells_from_trunk = false,
                                    const std::function<bool(int, int, int)>* congested = nullptr,
                                    bool panel_only = false) {
    // panel_only (MYGR_TA_PANEL, notes/investigate/change2_ta_1030.md): no narrowing. Only a trunk whose planned track
    // left its row becomes a run: its whole GCell span (end cells included) moves to the adjacent row, because a GCell
    // index is the one TA output DRT keeps (GuideProcessor.cpp:403-424). Needs a U: a same-net perpendicular wire on an
    // adjacent same-die layer through both end columns, reaching both rows. ta_guide_apply.py reverts a disconnected net.
    // congested (MYGR_TA_CF2_R2): (zero-based layer, gx, gy) -> true keeps that interior cell's full box (breaks the
    // run), so DRT keeps its track freedom where the GRT edge is near capacity. nullptr: unchanged behaviour.
    // cells_from_trunk (MYGR_TA_CF2): GCell indices come from the ROUTED trunk (on GCell centres); the assignment's
    // from/to carry the planned track as the perpendicular coordinate, which is a GCell centre only when the trunk did
    // not move, so the default keying drops every moved trunk as no_match. Default false: unchanged behaviour.
    std::map<int,const SubnetIdentity*> identity;
    for (const auto& id : bundle.identities) identity.emplace(id.plan_net, &id);
    std::map<int,const Net*> plan_net;
    for (const auto& n : bundle.input.nets) plan_net.emplace(n.id, &n);

    std::vector<Run> runs;
    std::map<int, CellMap> usage;
    for (const auto& a : planned.assignments) {
        ++stats.segments;
        const auto id = identity.find(a.net);
        const auto pn = plan_net.find(a.net);
        if (id == identity.end() || pn == plan_net.end() || a.trunk < 0 ||
            a.trunk >= static_cast<int>(pn->second->trunks.size()) ||
            a.layer < 0 || a.layer >= static_cast<int>(bundle.input.layers.size()) ||
            a.layer >= static_cast<int>(ctx.layer_names.size())) { ++stats.no_match; continue; }
        if (a.layer != pn->second->trunks[a.trunk].layer) ++stats.relayered;
        const int sn = id->second->solution_net;
        if (sn < 0 || sn >= static_cast<int>(solution.nets.size())) { ++stats.no_match; continue; }
        const bool horizontal = bundle.input.layers[a.layer].direction == 0;
        const Point& kf = cells_from_trunk ? pn->second->trunks[a.trunk].from : a.from;
        const Point& kt = cells_from_trunk ? pn->second->trunks[a.trunk].to : a.to;
        const int gx0 = indexOf(ctx.x_center, kf.x_dbu), gx1 = indexOf(ctx.x_center, kt.x_dbu);
        const int gy0 = indexOf(ctx.y_center, kf.y_dbu), gy1 = indexOf(ctx.y_center, kt.y_dbu);
        if (gx0 < 0 || gx1 < 0 || gy0 < 0 || gy1 < 0 || (horizontal ? gy0 != gy1 : gx0 != gx1)) {
            ++stats.no_match; continue;
        }
        const int lo = horizontal ? std::min(gx0, gx1) : std::min(gy0, gy1);
        const int hi = horizontal ? std::max(gx0, gx1) : std::max(gy0, gy1);
        if (hi - lo < (panel_only ? 1 : 2)) { ++stats.no_interior; continue; }
        auto found = usage.find(sn);
        if (found == usage.end()) found = usage.emplace(sn, cellUsage(solution.nets[sn])).first;
        const int fixed = horizontal ? gy0 : gx0;
        const int want = horizontal ? 1 : 2;
        const auto& tracks = horizontal ? bundle.input.layers[a.layer].track_y_dbu
                                        : bundle.input.layers[a.layer].track_x_dbu;
        const int pitch = pitchAt(tracks, a.track_dbu);
        if (pitch <= 0) { ++stats.no_match; continue; }
        const long long cell_lo = horizontal ? ctx.y_lo[fixed] : ctx.x_lo[fixed];
        const long long cell_hi = horizontal ? ctx.y_hi[fixed] : ctx.x_hi[fixed];
        long long w_lo = a.track_dbu - static_cast<long long>(win) * pitch;
        long long w_hi = a.track_dbu + static_cast<long long>(win) * pitch;
        if (panel_only) {
            if (a.track_dbu >= cell_lo && a.track_dbu <= cell_hi) continue;  // stayed in its row: nothing DRT can keep
            const auto& row_lo = horizontal ? ctx.y_lo : ctx.x_lo;
            const auto& row_hi = horizontal ? ctx.y_hi : ctx.x_hi;
            int to = -1;
            for (const int n : {fixed - 1, fixed + 1})
                if (n >= 0 && n < static_cast<int>(row_lo.size()) && a.track_dbu >= row_lo[n] && a.track_dbu <= row_hi[n]) to = n;
            const auto use_of = [&](int l, int along, int row) -> const CellUse* {
                const auto c = found->second.find({l, horizontal ? along : row, horizontal ? row : along});
                return c == found->second.end() ? nullptr : &c->second;
            };
            bool clean = to >= 0;
            for (int g = lo; clean && g <= hi; ++g) {  // own cells: one subnet, no terminal, interior carries the trunk only
                const CellUse* u = use_of(a.layer, g, fixed);
                clean = u != nullptr && !u->multi && (u->mask & 8) == 0 && (g == lo || g == hi || u->mask == want);
            }
            const int cross = horizontal ? 2 : 1;
            const auto joined = [&](int end) {
                for (const int l : {a.layer - 1, a.layer + 1}) {
                    if (l < 0 || l >= static_cast<int>(bundle.input.layers.size()) ||
                        bundle.input.layers[l].die != bundle.input.layers[a.layer].die) continue;
                    const CellUse* at = use_of(l, end, fixed);
                    const CellUse* next = use_of(l, end, to);
                    if (at != nullptr && next != nullptr && (at->mask & cross) != 0 && (next->mask & cross) != 0) return true;
                }
                return false;
            };
            if (!clean || !joined(lo) || !joined(hi)) { ++stats.panel_refused; continue; }
            runs.push_back({id->second->name, ctx.layer_names[a.layer], horizontal,
                            horizontal ? ctx.x_lo[lo] : ctx.y_lo[lo], horizontal ? ctx.x_hi[hi] : ctx.y_hi[hi],
                            cell_lo, cell_hi, row_lo[to], row_hi[to]});
            ++stats.runs; ++stats.panel_moves;
            continue;
        }
        if (a.track_dbu < cell_lo || a.track_dbu > cell_hi) { ++stats.outside_cell; continue; }
        w_lo = std::max(w_lo, cell_lo); w_hi = std::min(w_hi, cell_hi);
        bool narrowed = false;
        int run_begin = -1;
        for (int g = lo + 1; g <= hi; ++g) {          // g == hi is the end cell: never narrowed
            bool ok = false;
            if (g < hi) {
                const auto cell = found->second.find({a.layer, horizontal ? g : fixed, horizontal ? fixed : g});
                ok = cell != found->second.end() && cell->second.mask == want && !cell->second.multi;
                if (ok && congested != nullptr && (*congested)(a.layer, horizontal ? g : fixed, horizontal ? fixed : g)) {
                    ok = false; ++stats.cong_skipped;
                } else if (ok) ++stats.cells_narrowed; else ++stats.cells_shared;
            }
            if (ok && run_begin < 0) run_begin = g;
            if (!ok && run_begin >= 0) {
                const int last = g - 1;
                runs.push_back(
                    {id->second->name, ctx.layer_names[a.layer], horizontal,
                     horizontal ? ctx.x_lo[run_begin] : ctx.y_lo[run_begin],
                     horizontal ? ctx.x_hi[last] : ctx.y_hi[last],
                     cell_lo, cell_hi, w_lo, w_hi});
                narrowed = true; ++stats.runs; run_begin = -1;
                if (cells_from_trunk && a.track_dbu != (horizontal ? kf.y_dbu : kf.x_dbu)) ++stats.moved_runs;
            }
        }
        if (narrowed) ++stats.trunks_narrowed;
    }

    return runs;
}

// One line per run: net layer H|V along_lo along_hi cell_lo cell_hi win_lo win_hi.
// Written via tmp + rename; the tmp file is removed on failure.
inline bool writeRuns(const std::string& path, const std::vector<Run>& runs, std::string* error) {
    const std::string tmp = path + ".ta.tmp";
    {
        std::ofstream out(tmp, std::ios::binary);
        for (const auto& r : runs) {
            if (r.net.find_first_of(" \t") != std::string::npos) continue;
            out << r.net << ' ' << r.layer_name << ' ' << (r.horizontal ? 'H' : 'V') << ' '
                << r.along_lo << ' ' << r.along_hi << ' ' << r.cell_lo << ' ' << r.cell_hi
                << ' ' << r.win_lo << ' ' << r.win_hi << '\n';
        }
        out.flush();
        if (!out) { std::remove(tmp.c_str()); if (error) *error = "cannot_write_plan"; return false; }
    }
    if (std::rename(tmp.c_str(), path.c_str()) != 0) {
        std::remove(tmp.c_str()); if (error) *error = "cannot_rename_plan"; return false;
    }
    return true;
}

} // namespace f3dgr::track_plan::guide_writeback
