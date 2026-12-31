#pragma once
#include "guide_post_core.hpp"
#include <chrono>
namespace f3dgr::guide_post {
struct Pin {
    std::vector<Cell> cells, real;
    double cap = 0.0, slack = std::numeric_limits<double>::quiet_NaN();
};
using Cells = std::set<Cell>;
using Stats = std::map<std::string, int>;
using Delays = std::map<Cell, double>;
struct Usage {
    int nx = 0, ny = 0;
    std::map<int, int> capacity;
    std::map<int, std::vector<unsigned short>> count;
    bool full(Cell c) {
        if (c[0] < 0 || c[1] < 0 || c[0] >= nx || c[1] >= ny)
            return true;
        auto cap = capacity.find(c[2]);
        if (cap == capacity.end())
            return true;
        auto it = count.find(c[2]);
        return it != count.end() && it->second[c[0] * ny + c[1]] >= cap->second;
    }
    void add(Cell c, int delta) {
        auto &a = count[c[2]];
        if (a.empty())
            a.resize(nx * ny);
        auto &v = a[c[0] * ny + c[1]];
        v = std::max(0, int(v) + delta);
    }
};
struct Trunk {
    int L, t, a, b;
    Cell cell(int along, int row) const {
        return horizontal(L) ? Cell{along, row, L} : Cell{row, along, L};
    }
};
inline std::vector<Trunk> runs(const Cells &cells) {
    std::map<std::pair<int, int>, std::vector<int>> tracks;
    for (auto c : cells)
        tracks[{c[2], horizontal(c[2]) ? c[1] : c[0]}].push_back(horizontal(c[2]) ? c[0] : c[1]);
    std::vector<Trunk> out;
    for (auto &entry : tracks) {
        auto &v = entry.second;
        std::sort(v.begin(), v.end());
        int a = v[0], b = a;
        for (size_t i = 1; i < v.size(); ++i) {
            if (v[i] != b + 1) {
                out.push_back({entry.first.first, entry.first.second, a, b});
                a = v[i];
            }
            b = v[i];
        }
        out.push_back({entry.first.first, entry.first.second, a, b});
    }
    return out;
}
inline std::vector<Box> boxesOf(const Cells &cells) {
    std::vector<Box> out;
    for (auto t : runs(cells)) {
        auto a = t.cell(t.a, t.t), b = t.cell(t.b, t.t);
        out.push_back({t.L, a[0], a[1], b[0], b[1]});
    }
    return out;
}
inline Cells cellsOf(const std::vector<Box> &boxes) {
    Cells out;
    for (auto b : boxes)
        for (int x = b.x1; x <= b.x2; ++x)
            for (int y = b.y1; y <= b.y2; ++y)
                out.insert({x, y, b.L});
    return out;
}
inline double wireLength(const std::vector<Box> &boxes) {
    double w = 0;
    for (auto b : boxes)
        w += b.x2 - b.x1 + b.y2 - b.y1;
    return w;
}
inline Delays delayOf(const std::vector<Box> &boxes, const Pins &cells,
                      const std::vector<double> &caps, int root, const Rc &rc,
                      double* total_cap_ff = nullptr, bool canonical = false) {
    auto values = elmore(boxes, cells, caps, root, rc, total_cap_ff, nullptr, canonical);
    return Delays(values.begin(), values.end());
}
inline double pinDelay(const Delays &e, const Pin &p) {
    for (auto c : p.cells) {
        auto it = e.find(c);
        if (it != e.end())
            return it->second;
    }
    return std::numeric_limits<double>::quiet_NaN();
}
// Fixed-reference electrical objective. The source price already includes
// the weighted cell-load response and, for a projected remote side, ALL shared
// upstream resistors (including critical sibling branches).
struct ElectricalObjective {
    std::vector<double> pin_weight;
    double driver_price_ps_per_ff = 0.0;
    double value(const Delays& delays, double total_cap_ff,
                 const std::vector<Pin>& pins, int root) const {
        if (pin_weight.size() != pins.size() || !std::isfinite(total_cap_ff) ||
            total_cap_ff < 0 || !std::isfinite(driver_price_ps_per_ff) ||
            driver_price_ps_per_ff < 0) return std::numeric_limits<double>::quiet_NaN();
        double loss = driver_price_ps_per_ff * total_cap_ff;
        for (int k = 0; k < int(pins.size()); ++k) {
            if (!std::isfinite(pin_weight[k]) || pin_weight[k] < 0)
                return std::numeric_limits<double>::quiet_NaN();
            if (k == root || pin_weight[k] == 0) continue;
            const double d = pinDelay(delays, pins[k]);
            if (!std::isfinite(d)) return std::numeric_limits<double>::quiet_NaN();
            loss += pin_weight[k] * d;
        }
        return loss;
    }
};
inline std::pair<double, double> meanMax(const Delays &e, const std::vector<Pin> &pins, int root) {
    double sum = 0.0, maximum = 0.0;
    size_t count = 0;
    for (int k = 0; k < int(pins.size()); ++k)
        if (k != root) {
            double d = pinDelay(e, pins[k]);
            if (!std::isfinite(d))
                return {d, d};
            sum += d;
            maximum = std::max(maximum, d);
            ++count;
        }
    return {count ? sum / count : std::numeric_limits<double>::quiet_NaN(), maximum};
}
inline double slackScore(const Delays &before, const Delays &now, const std::vector<Pin> &pins,
                         int root) {
    double wns = 0.0, tns = 0.0;
    int negative = 0;
    for (int k = 0; k < int(pins.size()); ++k)
        if (k != root && std::isfinite(pins[k].slack)) {
            double d = pinDelay(now, pins[k]);
            if (!std::isfinite(d))
                return d;
            double s = pins[k].slack - (d - pinDelay(before, pins[k]));
            if (s < 0) {
                tns += s;
                ++negative;
                wns = std::min(wns, s);
            }
        }
    return tns + negative * wns;
}
struct Attachment {
    int column, L, ja, jb;
};
inline std::vector<Attachment> attachments(const Cells &kept, Trunk tr,
                                           const std::set<std::array<int, 2>> &pin2d, int lo,
                                           int hi) {
    std::vector<Attachment> out;
    auto at = [&](int c, int row, int L) {
        auto xy = tr.cell(c, row);
        xy[2] = L;
        return xy;
    };
    auto pin = [&](int c, int row) {
        auto xy = tr.cell(c, row);
        return pin2d.count({xy[0], xy[1]}) > 0;
    };
    auto junction = [&](int c, int w, int L) {
        if (pin(c, w))
            return true;
        for (int q : {L - 2, L + 2})
            if (q >= lo && q <= hi && kept.count(at(c, w, q)))
                return true;
        return false;
    };
    for (int c = tr.a; c <= tr.b; ++c) {
        bool hit = false;
        for (int L : {tr.L - 2, tr.L + 2}) {
            if (L < lo || L > hi || !kept.count(at(c, tr.t, L)))
                continue;
            int u = tr.t, v = tr.t;
            while (kept.count(at(c, u - 1, L)))
                --u;
            while (kept.count(at(c, v + 1, L)))
                ++v;
            int ja = tr.t, jb = tr.t;
            bool have_a = false, have_b = false;
            for (int w = tr.t - 1; w >= u; --w)
                if (junction(c, w, L)) {
                    ja = w;
                    have_a = true;
                    break;
                }
            for (int w = tr.t + 1; w <= v; ++w)
                if (junction(c, w, L)) {
                    jb = w;
                    have_b = true;
                    break;
                }
            int next = 2 * L - tr.L;
            bool further =
                pin(c, tr.t) || (next >= lo && next <= hi && kept.count(at(c, tr.t, next)));
            if (further || (!have_a && !have_b)) {
                if (!have_a && !have_b && !further)
                    continue;
            } else if (!have_a)
                ja = jb;
            else if (!have_b)
                jb = ja;
            out.push_back({c, L, ja, jb});
            hit = true;
        }
        if (!hit && pin(c, tr.t))
            out.push_back({c, -1, tr.t, tr.t});
    }
    return out;
}
struct TaResult {
    bool changed = false, reported = false;
    Cells cells;
    std::vector<double> report;
    double electrical_before=std::numeric_limits<double>::quiet_NaN();
    double electrical_after=std::numeric_limits<double>::quiet_NaN();
    // Journal actual old values: Usage::add clamps at zero, so inverse deltas
    // cannot restore a rejected candidate reliably.
    std::vector<std::pair<Cell, unsigned short>> usage_before;
    void rollbackUsage(Usage& usage) {
        for (auto i=usage_before.rbegin();i!=usage_before.rend();++i)
            usage.count.at(i->first[2]).at(i->first[0]*usage.ny+i->first[1])=i->second;
        usage_before.clear();
    }
};
inline TaResult repairTa(const std::vector<Box> &bg, int die, const std::vector<Pin> &pins,
                         int root, Usage &usage, Stats &stats, double seconds, const Rc &rc,
                         const ElectricalObjective* electrical = nullptr) {
    TaResult result;
    const int lo = die ? 22 : 2, hi = die ? 40 : 20;
    const auto start = std::chrono::steady_clock::now();
    Pins pin_lists;
    std::vector<double> caps;
    for (const auto &p : pins) {
        pin_lists.push_back(p.cells);
        caps.push_back(p.cap);
    }
    const PinIndex pin_index(pin_lists);
    Cells cells = cellsOf(bg);
    std::vector<Box> K, K2;
    if (!kept_rects(bg, pin_lists, lo, hi, K, false, nullptr, &pin_index) ||
        !kept_rects(boxesOf(cells), pin_lists, lo, hi, K2, false, nullptr, &pin_index)) {
        ++stats["skip_replay"];
        return result;
    }
    if (wireLength(K) != wireLength(K2)) {
        ++stats["skip_roundtrip"];
        return result;
    }
    double cap0=0;
    const auto E0 = delayOf(electrical ? bg : K, pin_lists, caps, root, rc, &cap0, electrical != nullptr);
    const auto m0 = meanMax(E0, pins, root);
    const double s0 = electrical ? -electrical->value(E0,cap0,pins,root)
                                 : slackScore(E0, E0, pins, root);
    if (!std::isfinite(m0.first) || !std::isfinite(s0)) {
        ++stats["skip_replay"];
        return result;
    }
    Cells pin_cells;
    std::set<std::array<int, 2>> pin2d;
    for (const auto &p : pins) {
        pin_cells.insert(p.real.begin(), p.real.end());
        pin_cells.insert(p.cells.begin(), p.cells.end());
    }
    for (auto c : pin_cells)
        pin2d.insert({c[0], c[1]});
    Cells keep = cells, kept = cellsOf(K);
    Delays Ec = E0;
    auto mc = m0;
    double sc = s0, wc = wireLength(K);
    auto order = runs(kept);
    order.erase(std::remove_if(order.begin(), order.end(), [](Trunk t) { return t.a == t.b; }),
                order.end());
    auto maxDelay = [&](Trunk t) {
        double d = 0.0;
        for (int c = t.a; c <= t.b; ++c) {
            auto it = Ec.find(t.cell(c, t.t));
            if (it != Ec.end())
                d = std::max(d, it->second);
        }
        return d;
    };
    std::vector<std::pair<Trunk, double>> ranked;
    ranked.reserve(order.size());
    for (auto tr : order)
        ranked.emplace_back(tr, maxDelay(tr));
    std::stable_sort(ranked.begin(), ranked.end(),
                     [](const auto &a, const auto &b) { return a.second > b.second; });
    for (size_t i = 0; i < order.size(); ++i)
        order[i] = ranked[i].first;
    int moves = 0;
    for (auto tr : order) {
        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() >
            seconds) {
            ++stats["skip_time"];
            break;
        }
        ++stats["trunks"];
        bool intact = true;
        for (int c = tr.a; c <= tr.b; ++c)
            if (!kept.count(tr.cell(c, tr.t))) {
                intact = false;
                break;
            }
        if (!intact)
            continue;
        auto atts = attachments(kept, tr, pin2d, lo, hi);
        auto wl = [&](int row) {
            int cost = 0;
            for (auto a : atts)
                cost += std::max(a.jb, row) - std::min(a.ja, row);
            return cost;
        };
        int base = wl(tr.t);
        std::set<int> rows;
        for (auto a : atts) {
            rows.insert(a.ja);
            rows.insert(a.jb);
        }
        rows.erase(tr.t);
        std::vector<std::tuple<int, int, int>> candidates;
        for (int row : rows) {
            int cost = wl(row);
            if (cost < base)
                candidates.emplace_back(cost - base, std::abs(row - tr.t), row);
        }
        if (candidates.empty())
            continue;
        ++stats["trunks_gain"];
        std::sort(candidates.begin(), candidates.end());
        for (auto candidate : candidates) {
            int row = std::get<2>(candidate);
            Cells next = keep, add;
            for (int c = tr.a; c <= tr.b; ++c) {
                auto k = tr.cell(c, tr.t), a = k, b = k;
                a[2] -= 2;
                b[2] += 2;
                if (!(keep.count(a) && keep.count(b)) && !pin_cells.count(k))
                    next.erase(k);
                add.insert(tr.cell(c, row));
            }
            bool valid = true;
            for (auto a : atts) {
                int L = a.L;
                if (L < 0) {
                    L = tr.L - 2;
                    if (L < lo)
                        L = tr.L + 2;
                    if (L > hi) {
                        valid = false;
                        break;
                    }
                }
                for (int w = std::min(tr.t, row); w <= std::max(tr.t, row); ++w) {
                    auto c = tr.cell(a.column, w);
                    c[2] = L;
                    add.insert(c);
                }
            }
            if (!valid)
                continue;
            for (auto it = add.begin(); it != add.end();)
                if (next.count(*it))
                    it = add.erase(it);
                else
                    ++it;
            next.insert(add.begin(), add.end());
            bool full = false;
            for (auto c : add)
                if (usage.full(c)) {
                    full = true;
                    break;
                }
            if (full) {
                ++stats["usage_blocked"];
                continue;
            }
            std::vector<Box> K1;
            auto next_boxes = boxesOf(next);
            if (!kept_rects(next_boxes, pin_lists, lo, hi, K1, false, nullptr, &pin_index)) {
                ++stats["refused_reach"];
                continue;
            }
            double w1 = wireLength(K1);
            // Replay length is an independent necessary condition. Reject here
            // before constructing the candidate RC tree; neither delayOf nor
            // the electrical objective can make this candidate admissible.
            // Keep the historical rejection counter and decision order.
            if (w1 >= wc) {
                ++stats["refused_replay"];
                ++stats["refused_wire_before_rc"];
                continue;
            }
            double cap1=0;
            auto E1 = delayOf(electrical ? next_boxes : K1, pin_lists, caps, root, rc, &cap1, electrical != nullptr);
            auto m1 = meanMax(E1, pins, root);
            double s1 = electrical ? -electrical->value(E1,cap1,pins,root)
                                    : slackScore(E0, E1, pins, root);
            if (!std::isfinite(m1.first) || !std::isfinite(s1) ||
                (!electrical && (m1.first > mc.first || m1.second > mc.second)) || s1 < sc) {
                ++stats["refused_replay"];
                continue;
            }
            auto updateUsage = [&](Cell c,int delta) {
                auto it=usage.count.find(c[2]);
                const unsigned short old=it==usage.count.end()?0:it->second.at(c[0]*usage.ny+c[1]);
                result.usage_before.emplace_back(c,old);
                usage.add(c,delta);
            };
            for (auto c : add)
                updateUsage(c, 1);
            for (auto c : keep)
                if (!next.count(c))
                    updateUsage(c, -1);
            keep = std::move(next);
            Ec = std::move(E1);
            mc = m1;
            sc = s1;
            wc = w1;
            kept = cellsOf(K1);
            ++moves;
            ++stats["moves"];
            break;
        }
    }
    int crit = -1;
    for (int k = 0; k < int(pins.size()); ++k)
        if (k != root && std::isfinite(pins[k].slack) &&
            (crit < 0 || pins[k].slack < pins[crit].slack))
            crit = k;
    double ecrit = crit < 0 ? 0.0 : pinDelay(E0, pins[crit]),
           dw = crit < 0 ? 0.0 : ecrit - pinDelay(Ec, pins[crit]);
    result.reported = true;
    if (electrical) {result.electrical_before=-s0;result.electrical_after=-sc;}
    result.report = {double(pins.size()), double(moves), wireLength(K), wc, m0.first, mc.first,
                     m0.second,           mc.second,     ecrit,         dw};
    if (!moves)
        return result;
    for (auto c : cells)
        if (pin_cells.count(c) && !keep.count(c)) {
            ++stats["reverted_lost_pin"];
            result.rollbackUsage(usage);
            return result;
        }
    result.changed = true;
    result.cells = std::move(keep);
    return result;
}
} // namespace f3dgr::guide_post
