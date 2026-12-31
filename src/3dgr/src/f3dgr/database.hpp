// database 模块：实现片段按旧 aggregate 顺序组织。
// 这里只移动代码边界，不改变搜索顺序、资源语义或提交时机。
// 直接 include 时加载 model.hpp；aggregate 内部由 PART 宏精确选择片段。
#ifndef F3DGR_DATABASE_INTERNAL_INCLUDE
#include "model.hpp"
#endif

#if defined(F3DGR_DATABASE_PART_1)
// ---- moved source boundary: database/database.hpp ----

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <limits>
#include <tuple>


#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <memory>
#include "routing_flow.hpp"

namespace graph { namespace initial_route_detail {
struct FrozenGroupPhysicalGraphCpu;
} }

// Encoded detailed-routing coordinates are a shared database value; index
// conversion and route/resource ownership remain in their existing modules.
struct GridCoord {
    int l;
    int x;
    int y;
};

namespace f3dgr {

// A typed, layer-local view of detailed-routing access pressure.  The graph
// adapter builds one bucket for each (die, routing layer, GCell).  Keeping the
// layer buckets separate is important: relieving M8 must not hide a newly
// congested M2 landing site.
struct PhysicalAccessBucketMetric {
    // Worst utilization over every cell in the bucket.  Detailed routing can
    // fail before the coarse GCell edge reaches 100%, so sub-capacity load is
    // part of the physical-routability image rather than invisible headroom.
    double worst_utilization = 0.0;
    double total_excess = 0.0;
    // Separable load-balancing energy sum(D^2 / C).  Its marginal price 2D/C
    // is defined throughout the legal range, needs no hand-tuned utilization
    // threshold, and grows when demand is concentrated instead of spread over
    // available tracks.  Zero-capacity cells use D^2 and remain protected by
    // the hard new-overfull guard below.
    double convex_energy = 0.0;
    int overfull_cells = 0;
};

inline bool validPhysicalAccessBucketMetric(
    const PhysicalAccessBucketMetric& metric) noexcept {
    return std::isfinite(metric.worst_utilization) &&
        metric.worst_utilization >= 0.0 &&
        std::isfinite(metric.total_excess) && metric.total_excess >= 0.0 &&
        std::isfinite(metric.convex_energy) && metric.convex_energy >= 0.0 &&
        metric.overfull_cells >= 0;
}

// Frozen-gradient price used inside the factorized Pattern search.  The
// background is the authoritative ledger with the current net removed, so
// this price is linear in candidate demand and remains exactly additive when
// a scaffold is split into segments and junction transitions.  Publication
// never trusts this approximation: it recomputes the exact quadratic energy
// and hard capacity crossings for the complete replacement.
inline double physicalAccessLinearizedAdditionPrice(
    double background_demand,
    double added_demand,
    double capacity,
    double capacity_tolerance = 0.001) noexcept {
    if (!std::isfinite(background_demand) || background_demand < 0.0 ||
        !std::isfinite(added_demand) || added_demand < 0.0 ||
        !std::isfinite(capacity) || capacity < 0.0 ||
        !std::isfinite(capacity_tolerance) || capacity_tolerance < 0.0)
        return std::numeric_limits<double>::quiet_NaN();
    // The +1 is the centered discrete marginal of D^2.  It gives an empty
    // resource a finite price without introducing a utilization threshold.
    const double price = (2.0 * background_demand + 1.0) * added_demand;
    return capacity > capacity_tolerance ? price / capacity : price;
}

// Exact after-minus-before result on all touched layer/GCell buckets.
// `regressed_buckets` and `improved_buckets` are computed independently per
// die/layer, so aggregate energy cannot compensate across resource types.
struct PhysicalAccessTypedDelta {
    bool valid = false;
    PhysicalAccessBucketMetric before;
    PhysicalAccessBucketMetric after;
    int touched_cells = 0;
    int touched_buckets = 0;
    int regressed_buckets = 0;
    int improved_buckets = 0;
    int new_overfull_cells = 0;
    int relieved_overfull_cells = 0;

    double worst_utilization_delta() const noexcept {
        return after.worst_utilization - before.worst_utilization;
    }
    double overfull_cell_delta() const noexcept {
        return static_cast<double>(after.overfull_cells -
                                   before.overfull_cells);
    }
    double total_excess_delta() const noexcept {
        return after.total_excess - before.total_excess;
    }
    double convex_energy_delta() const noexcept {
        return after.convex_energy - before.convex_energy;
    }
};

inline int comparePhysicalAccessBucketMetric(
    const PhysicalAccessBucketMetric& lhs,
    const PhysicalAccessBucketMetric& rhs,
    double tolerance = 1.0e-9) noexcept {
    if (!validPhysicalAccessBucketMetric(lhs) ||
        !validPhysicalAccessBucketMetric(rhs) ||
        !std::isfinite(tolerance) || tolerance < 0.0)
        return 0;
    auto compare = [tolerance](double a, double b) {
        const double scale = std::max(1.0, std::max(std::fabs(a),
                                                    std::fabs(b)));
        const double epsilon = tolerance * scale;
        return a < b - epsilon ? -1 : (a > b + epsilon ? 1 : 0);
    };
    int result = compare(lhs.worst_utilization, rhs.worst_utilization);
    if (result != 0) return result;
    if (lhs.overfull_cells != rhs.overfull_cells)
        return lhs.overfull_cells < rhs.overfull_cells ? -1 : 1;
    result = compare(lhs.total_excess, rhs.total_excess);
    if (result != 0) return result;
    return compare(lhs.convex_energy, rhs.convex_energy);
}

inline bool physicalAccessNonRegressing(
    const PhysicalAccessTypedDelta& delta) noexcept {
    // A physical-access capacity crossing is layer- and GCell-local.  Relief
    // on another layer cannot make a newly overfull landing/access cell
    // legal, even when the aggregate number of hotspots decreases.
    if (!delta.valid || delta.new_overfull_cells > 0)
        return false;
    const auto nonpositive = [](double value, double before, double after) {
        const double scale = std::max(
            1.0, std::max(std::fabs(before), std::fabs(after)));
        return value <= 1.0e-9 * scale;
    };
    // Safe headroom may still absorb a detour on another layer.  The exact
    // global excess, worst utilization and convex energy must not regress,
    // and the guard above forbids crossing capacity in any touched cell.
    return nonpositive(delta.total_excess_delta(),
                       delta.before.total_excess,
                       delta.after.total_excess) &&
        nonpositive(delta.worst_utilization_delta(),
                    delta.before.worst_utilization,
                    delta.after.worst_utilization) &&
        nonpositive(delta.convex_energy_delta(),
                    delta.before.convex_energy,
                    delta.after.convex_energy);
}

inline bool physicalAccessStrictlyImproves(
    const PhysicalAccessTypedDelta& delta) noexcept {
    return physicalAccessNonRegressing(delta) &&
        (delta.improved_buckets > 0 ||
         delta.relieved_overfull_cells > 0);
}

// Small accumulator used by the production graph adapter and contract tests.
// BucketId is normally (die, layer), while CellId is the encoded layer/GCell.
template <typename BucketId, typename CellId>
class PhysicalAccessDeltaAccumulator {
  public:
    bool add(const BucketId& bucket,
             const CellId& cell,
             double before_demand,
             double after_demand,
             double capacity,
             double capacity_tolerance = 0.001) {
        if (!std::isfinite(before_demand) || before_demand < 0.0 ||
            !std::isfinite(after_demand) || after_demand < 0.0 ||
            !std::isfinite(capacity) || capacity < 0.0 ||
            !std::isfinite(capacity_tolerance) || capacity_tolerance < 0.0) {
            valid_ = false;
            return false;
        }
        auto& cells = buckets_[bucket];
        if (cells.find(cell) != cells.end()) {
            valid_ = false;
            return false;
        }
        cells.emplace(cell, CellState{before_demand, after_demand, capacity,
                                      capacity_tolerance});
        return true;
    }

    PhysicalAccessTypedDelta finish() const {
        PhysicalAccessTypedDelta result;
        if (!valid_) return result;
        result.valid = true;
        for (const auto& bucket_entry : buckets_) {
            PhysicalAccessBucketMetric before;
            PhysicalAccessBucketMetric after;
            for (const auto& cell_entry : bucket_entry.second) {
                const CellState& cell = cell_entry.second;
                addCell(cell.before_demand, cell.capacity,
                        cell.capacity_tolerance, before);
                addCell(cell.after_demand, cell.capacity,
                        cell.capacity_tolerance, after);
                const bool before_over = overfull(
                    cell.before_demand, cell.capacity,
                    cell.capacity_tolerance);
                const bool after_over = overfull(
                    cell.after_demand, cell.capacity,
                    cell.capacity_tolerance);
                result.new_overfull_cells += !before_over && after_over;
                result.relieved_overfull_cells += before_over && !after_over;
                ++result.touched_cells;
            }
            result.before.worst_utilization = std::max(
                result.before.worst_utilization,
                before.worst_utilization);
            result.before.total_excess += before.total_excess;
            result.before.convex_energy += before.convex_energy;
            result.before.overfull_cells += before.overfull_cells;
            result.after.worst_utilization = std::max(
                result.after.worst_utilization,
                after.worst_utilization);
            result.after.total_excess += after.total_excess;
            result.after.convex_energy += after.convex_energy;
            result.after.overfull_cells += after.overfull_cells;
            const int comparison = comparePhysicalAccessBucketMetric(
                after, before);
            result.regressed_buckets += comparison > 0;
            result.improved_buckets += comparison < 0;
            ++result.touched_buckets;
        }
        if (!validPhysicalAccessBucketMetric(result.before) ||
            !validPhysicalAccessBucketMetric(result.after))
            return {};
        return result;
    }

  private:
    struct CellState {
        double before_demand = 0.0;
        double after_demand = 0.0;
        double capacity = 0.0;
        double capacity_tolerance = 0.001;
    };

    static bool overfull(double demand,
                         double capacity,
                         double tolerance) noexcept {
        return capacity > tolerance ? demand > capacity + tolerance
                                    : demand > tolerance;
    }

    static void addCell(double demand,
                        double capacity,
                        double tolerance,
                        PhysicalAccessBucketMetric& metric) noexcept {
        if (capacity > tolerance) {
            const double excess = std::max(0.0, demand - capacity);
            const double utilization = demand / capacity;
            metric.worst_utilization = std::max(
                metric.worst_utilization, utilization);
            metric.total_excess += excess;
            metric.convex_energy += demand * demand / capacity;
            metric.overfull_cells += demand > capacity + tolerance;
            return;
        }
        // A zero-track access cell is a distinct hard resource.  Use a finite
        // utilization sentinel so metrics remain serializable/checkpointable.
        const double excess = demand > tolerance ? demand : 0.0;
        metric.worst_utilization = std::max(
            metric.worst_utilization, excess > 0.0 ? 1.0e12 : 0.0);
        metric.total_excess += excess;
        metric.convex_energy += excess * excess;
        metric.overfull_cells += excess > 0.0;
    }

    bool valid_ = true;
    std::map<BucketId, std::map<CellId, CellState>> buckets_;
};

}  // namespace f3dgr

#include <numeric>
#include <thread>

namespace db {

void net::init_with_name_slack(int num, vector<vector<int>> &access_points, vector<string> &pin_name, vector<double> &pin_slack, int xmin, int xmax, int ymin, int ymax, const vector<int> *preferred_access) {
    assert(pins.empty());
    pin_names.assign(pin_name.begin(), pin_name.begin() + num);
    validation_pins.clear();
    pin_access_groups.clear();
    preferred_pin_access.clear();
    committed_pin_access.clear();
    pin_access_groups.reserve(max(0, num));
    {
        std::unordered_set<int> seen_validation_pin;
        for(int i = 0; i < num; i++) {
            vector<int> group;
            group.reserve(max(0, access_points[i][0]));
            for(int idx = 1; idx <= access_points[i][0]; idx++) {
                int ap = access_points[i][idx];
                group.push_back(ap);
                if(seen_validation_pin.insert(ap).second)
                    validation_pins.push_back(ap);
            }
            if(!group.empty()) pin_access_groups.push_back(std::move(group));
        }
    }
    preferred_pin_access.reserve(pin_access_groups.size());
    committed_pin_access.assign(pin_access_groups.size(), -1);
    for(size_t group = 0; group < pin_access_groups.size(); ++group) {
        int preferred = pin_access_groups[group].front();
        if(preferred_access != nullptr && group < preferred_access->size() &&
           find(pin_access_groups[group].begin(), pin_access_groups[group].end(),
                (*preferred_access)[group]) != pin_access_groups[group].end()) {
            preferred = (*preferred_access)[group];
        }
        preferred_pin_access.push_back(preferred);
    }
    hpwl = xmax - xmin + ymax - ymin;
    int center_2x = xmin + xmax, center_2y = ymin + ymax;
    std::unordered_set<int> p, p2D;

    vector<int> enumerated_idx(num), best_idx(num);
    int min_diff = 1e9, min_metric = 0;
    //WCY: For ALL the possible access points selection,
    //calculate the min_diff and min_metric (distance) with its corresponding pin access points selection (best_idx)
    //Global optimal for a net, but with great complexity
    function<void(int)> enumerate = [&] (int cur) {
        if(cur == num) {
            int diff = 0, metric = 0;
            for(int i = 0; i < num; i++) {
                int xi = access_points[i][enumerated_idx[i]] / Y % X, yi = access_points[i][enumerated_idx[i]] % Y;
                metric += abs(2 * xi - center_2x) + abs(2 * yi - center_2y);
                for(int j = 0; j < i; j++) {
                    int xj = access_points[j][enumerated_idx[j]] / Y % X, yj = access_points[j][enumerated_idx[j]] % Y;
                    diff += (xi != xj) + (yi != yj);
                }
            }
            if(diff < min_diff || (diff == min_diff && metric < min_metric)) {
                best_idx = enumerated_idx;
                min_diff = diff;
                min_metric = metric;

            }
        } else {
            for(int idx = 1; idx <= access_points[cur][0]; idx++) {
                enumerated_idx[cur] = idx;
                enumerate(cur + 1);
            }
        }
    };

    if(f3dgr::routing_flow::timing3d()) {
        // The initial-tree planner and timing owner use the adapter's chosen
        // AP for each terminal. Publish that same image into routing pins;
        // reselecting here would leave preferred metadata and geometry apart.
        for(int i = 0; i < num; i++) {
            const int selected_pin = preferred_pin_access.at(i);
            p.insert(selected_pin);
            p2D.insert(selected_pin % (X * Y));
            auto it = this->loc_to_slack.find(selected_pin % (X * Y));
            if(it == this->loc_to_slack.end() || pin_slack[i] < it->second)
                this->loc_to_slack[selected_pin % (X * Y)] = pin_slack[i] > 0 ? 0 : pin_slack[i];
            if(i == 0) driver_pin = selected_pin;
        }
    } else if(num <= 4) {
        //WCY: global optimal pin access points for a net
        enumerate(0);
        driver_pin = access_points[0][best_idx[0]]; //WCY: The first pin is the driver pin.
        for(int i = 0; i < num; i++) {
            p.insert(access_points[i][best_idx[i]]);
            p2D.insert(access_points[i][best_idx[i]] % (X * Y));
            //WCY: record slack of this 2D location
            auto it = this->loc_to_slack.find(access_points[i][best_idx[i]] % (X * Y));
            if (it == this->loc_to_slack.end() || pin_slack[i] < it->second) {
                this->loc_to_slack[access_points[i][best_idx[i]] % (X * Y)] = pin_slack[i] > 0 ? 0: pin_slack[i];
            }
        }
    } else {
        //WCY: find the pin access point which is near the net center
        for(int i = 0; i < num; i++) {
            int min_dist = 1e9, selected_pin = -1;
            for(int j = 1; j <= access_points[i][0]; j++) {
                int pin = access_points[i][j], dist = abs(pin / Y % X * 2 - center_2x) + abs(pin % Y * 2 - center_2y);
                if(dist < min_dist) {
                    min_dist = dist;
                    selected_pin = pin;
                }
            }
            assert(selected_pin >= 0);
            p.insert(selected_pin);
            p2D.insert(selected_pin % (X * Y));
            //WCY: record slack of this 2D location
            auto it = this->loc_to_slack.find(selected_pin % (X * Y));
            if (it == this->loc_to_slack.end() || pin_slack[i] < it->second) {
                this->loc_to_slack[selected_pin % (X * Y)] = pin_slack[i] > 0 ? 0: pin_slack[i];
            }
            if(i == 0) driver_pin = selected_pin; //WCY: The first pin is the driver pin.
        }
    }
    //WCY: same position but different layer: extra_routes
    if(p2D.size() < p.size()) {
        std::unordered_map<int, int> pmax, pmin;
        for(auto e : p) {
            int pos_2D = e % (X * Y);
            pmax[pos_2D] = pmax.count(pos_2D) ? max(pmax[pos_2D], e) : e;
            pmin[pos_2D] = pmin.count(pos_2D) ? min(pmin[pos_2D], e) : e;
        }
        for(auto e : p2D) {
            pins.emplace_back(pmax[e]);
            if(pmin[e] != pmax[e]) {
                extra_routes.emplace_back(pmin[e]);
                extra_routes.emplace_back(pmax[e]);
            }
        }
    } else {
        pins.reserve(p.size());
        for(auto e : p) pins.emplace_back(e);
    }
#ifndef NDEBUG
    for (int pin : pins) {
        assert(pin >= 0);
        layer_index::assert_valid_encoded(pin, X, Y, L, "db::net::init_with_name_slack pin (l_db cap)");
    }
    for (size_t er = 0; er + 1 < extra_routes.size(); er += 2) {
        layer_index::assert_valid_encoded(extra_routes[er], X, Y, L, "db::net::init_with_name_slack extra_routes a");
        layer_index::assert_valid_encoded(extra_routes[er + 1], X, Y, L, "db::net::init_with_name_slack extra_routes b");
    }
#endif
    //WCY: calculate WNS and TNS for a net
    wns = (pin_slack[0] > ABNORMAL_SLACK_THRESHOLD) ? 0.0 : pin_slack[0]; // dirver pin slack = worst path slack, ignore value like 1e30
    // sum of negative drain pin slack = total negative slack
    tns = 0.0;
    for(int i = 1; i < num; i++) {tns += (pin_slack[i] > 0 ? 0: pin_slack[i]);}
    if(num > 1) tns /= (num - 1); // tns per path actually
    if(wns < db::worst_wns) db::worst_wns = wns;
    if(tns < db::worst_tns) db::worst_tns = tns;
}


// 并行计算均值
float parallelMeanWns(const std::vector<net>& nets) {
    const int num_threads = mygr_cpu_worker_count(8);
    std::vector<std::thread> threads(num_threads);
    std::vector<float> local_sums(num_threads, 0.0f);

    int chunk_size = nets.size() / num_threads;
    for (int i = 0; i < num_threads; ++i) {
        int start = i * chunk_size;
        int end = (i == num_threads - 1) ? nets.size() : start + chunk_size;
        threads[i] = std::thread([&nets, start, end, &local_sums, i] {
            float sum = 0.0f;
            for (int j = start; j < end; ++j) {
                // normalized by worst_wns
                sum += nets[j].wns / worst_wns;
            }
            local_sums[i] = sum;
        });
    }

    for (auto& t : threads) t.join();
    return std::accumulate(local_sums.begin(), local_sums.end(), 0.0f) / nets.size();
}

// 并行计算标准差
float parallelStdDevWns(const std::vector<net>& nets, float mean) {
    const int num_threads = mygr_cpu_worker_count(8);
    std::vector<std::thread> threads(num_threads);
    std::vector<float> local_variances(num_threads, 0.0f);

    int chunk_size = nets.size() / num_threads;
    for (int i = 0; i < num_threads; ++i) {
        int start = i * chunk_size;
        int end = (i == num_threads - 1) ? nets.size() : start + chunk_size;
        threads[i] = std::thread([&nets, mean, start, end, &local_variances, i] {
            float variance = 0.0f;
            for (int j = start; j < end; ++j) {
                // normalized by worst_wns
                float diff = nets[j].wns / worst_wns - mean;
                variance += diff * diff;
            }
            local_variances[i] = variance;
        });
    }

    for (auto& t : threads) t.join();
    float total_variance = std::accumulate(local_variances.begin(), local_variances.end(), 0.0f);
    return std::sqrt(total_variance / nets.size());
}
// 并行计算标准差
float parallelStdDevTns(const std::vector<net>& nets, float mean) {
    // WCY: tns is always negative
    // Assume that there is another half of positive values
    // And mean is always 0.0
    const int num_threads = mygr_cpu_worker_count(8);
    std::vector<std::thread> threads(num_threads);
    std::vector<float> local_variances(num_threads, 0.0f);

    int chunk_size = nets.size() / num_threads;
    for (int i = 0; i < num_threads; ++i) {
        int start = i * chunk_size;
        int end = (i == num_threads - 1) ? nets.size() : start + chunk_size;
        threads[i] = std::thread([&nets, mean, start, end, &local_variances, i] {
            float variance = 0.0f;
            for (int j = start; j < end; ++j) {
                // normalized by worst_wns
                float diff = nets[j].tns / worst_wns - mean;
                variance += diff * diff * 2;
            }
            local_variances[i] = variance;
        });
    }

    for (auto& t : threads) t.join();
    float total_variance = std::accumulate(local_variances.begin(), local_variances.end(), 0.0f);
    return std::sqrt(total_variance / (nets.size() * 2));
}

// 并行标准化
void parallelStandardize(std::vector<net>& nets) {
    if (nets.empty()) {
        db::worst_wns_std = 1.0;
        db::worst_tns_std = 1.0;
        return;
    }
    float wns_mean = parallelMeanWns(nets);
    float wns_std_dev = parallelStdDevWns(nets, wns_mean);
    float tns_std_dev = parallelStdDevTns(nets);

    // A legal timing graph can contain no negative slack, or every routed net
    // can have the same slack.  Both cases have zero variance.  Do not let
    // those inputs turn the normalized timing fields into inf/nan.
    constexpr float kMinimumStdDev = 1.0e-12f;
    if (!std::isfinite(wns_std_dev) || wns_std_dev < kMinimumStdDev)
        wns_std_dev = 1.0f;
    if (!std::isfinite(tns_std_dev) || tns_std_dev < kMinimumStdDev)
        tns_std_dev = 1.0f;

    db::worst_wns_std = 1.0 / wns_std_dev;
    db::worst_tns_std = 1.0 / tns_std_dev;


    const int num_threads = mygr_cpu_worker_count(8);
    std::vector<std::thread> threads(num_threads);

    int chunk_size = nets.size() / num_threads;
    for (int i = 0; i < num_threads; ++i) {
        int start = i * chunk_size;
        int end = (i == num_threads - 1) ? nets.size() : start + chunk_size;
        threads[i] = std::thread([&nets, wns_mean, wns_std_dev, tns_std_dev, start, end] {
            for (int j = start; j < end; ++j) {
                // normalized by worst_wns
                const double normalized_wns
                    = nets[j].wns / worst_wns / wns_std_dev;
                const double normalized_tns
                    = nets[j].tns / worst_tns / tns_std_dev;
                nets[j].std_wns = std::isfinite(normalized_wns)
                                      ? normalized_wns
                                      : 0.0f;
                nets[j].std_tns = std::isfinite(normalized_tns)
                                      ? normalized_tns
                                      : 0.0f;
                //nets[j].std_wns = nets[j].wns / worst_wns;
                //nets[j].std_tns = nets[j].tns / worst_wns;
            }
        });
    }

    for (auto& t : threads) t.join();
    return;
}


}  // namespace db

#endif  // F3DGR_DATABASE_PART_1

#if defined(F3DGR_DATABASE_NET_VALUE_PART)
// ---- moved source boundary: database/net_value_helpers.hpp ----

void net::calc_hpwl() {
    minx = MAX_X, maxx = 0, miny = MAX_Y, maxy = 0;
    for(auto p : pins) {
        GridCoord gc = IDX_decode(p);
        int x = gc.x, y = gc.y;
        minx = min(minx, x);
        maxx = max(maxx, x);
        miny = min(miny, y);
        maxy = max(maxy, y);
    }
    hpwl = maxx - minx + maxy - miny;
    if (hpwl == 0 && pins.size() > 1)
        hpwl = 1;
}


#endif  // F3DGR_DATABASE_NET_VALUE_PART

#if defined(F3DGR_DATABASE_PART_2)
// ---- moved source boundary: database/routing_database.hpp ----
#ifdef _OPENMP
#include <omp.h>
#endif

namespace graph {

static inline int clamp_route_head_cpu(const int *net_routes, int pin_cnt);
static inline void compute_presum_cpu();
static inline void compute_tcost_presum_cpu();

inline float fastExp(float exp)
{
    exp = 1.0f + exp / 8192.0f;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    exp *= exp;
    return exp;
}

inline bool append_route_segment_local(
    int *net_routes,
    unsigned char *net_routes_demand,
    int net_route_cap,
    unsigned char demand_factor,
    int p0,
    int p1) {
    int idx = net_routes[0];
    if (idx + 1 >= net_route_cap) {
        hostAtomicAdd(&route_segment_append_fail_count, 1ULL);
        return false;
    }
    net_routes_demand[idx] = demand_factor;
    net_routes[idx] = p0;
    net_routes[idx + 1] = p1;
    net_routes[0] = idx + 2;
    return true;
}

// net_routes[0] is next int-slot to write; route list uses pairs (net_routes[i], net_routes[i+1]) with demand in net_routes_demand[i].
// Clamp corrupted headers so commit/report kernels never scan past this net's managed slice.
inline int net_routes_scan_limit(const int *net_routes, int pin_cnt) {
    long long cap_ll = (long long)pin_cnt * (long long)ROUTE_PER_PIN;
    int cap = (cap_ll > (long long)INT_MAX) ? INT_MAX : (int)cap_ll;
    int h = net_routes[0];
    if (h < 1) return 1;
    if (h > cap) h = cap;
    // Valid layouts use odd headers (1,3,5,...); drop a stray even tail if present.
    if (((h - 1) & 1) != 0) h--;
    if (h < 1) return 1;
    return h;
}

inline double get_path_factor(float node_slack, char node_depth){
    if(GLOBAL_PARAM_CUDB2 < 1.50f)
        return 1.0f;
    return graph::fastExp(12.0f * (node_slack - 1.0f));
}

inline double sort_score(int hpwl, int pin_cnt, int max_edge, double wns, double tns){
    if(!TIMING_ENABLED) return hpwl / (pin_cnt - 1);
    wns = (wns < 0.0) ? 0.0 : wns;
    return 1024 * tns + hpwl / (pin_cnt - 1);
}

inline double get_timing_factor(double wns, double tns, int ripup_iter = 0){
    if (VIA_TIMING_COST == 0.0f) return 0.0;
    float c1, c2, c3, x, wns_score;

    wns = (wns > 0) ? wns : 0.0;
    c1 = 1.0f;
    c2 = 0.30f * 1e-3f;
    c3 = c1 * 3.00f;
    x = static_cast<float>(max(-30.0, min(-c1 * wns + c3, 30.0)));
    wns_score = c2 * (1 / (1 + fastExp(x)) - 1 / (1 + fastExp(c3)));
    if(GLOBAL_PARAM_CUDB2 < 0.50f)
        return 0.0f;
    else
        return wns_score;
}
inline double wire_segment_timing_cost(int layer, int xmin, int xmax, int ymin, int ymax) {
    if (VIA_TIMING_COST == 0.0f || tcost_presum == nullptr) return 0.0;
    if (!IDX_in_bounds(layer, xmin, ymin) || !IDX_in_bounds(layer, xmax, ymax)) return INF;
    return tcost_presum[IDX(layer, xmax, ymax)] - tcost_presum[IDX(layer, xmin, ymin)];
}


inline double wire_segment_cost(int layer, int xmin, int xmax, int ymin, int ymax) {
    if (!IDX_in_bounds(layer, xmin, ymin) || !IDX_in_bounds(layer, xmax, ymax)) return INF;
    return presum[IDX(layer, xmax, ymax)] - presum[IDX(layer, xmin, ymin)];
}

inline double ratio_overflow_loss_value(float capacity, double demand, double scale) {
    return f3dgr::routing_congestion_potential::mazeEdgeLoss(
        static_cast<double>(capacity), demand, scale);
}

inline double scaled_overflow_exp_potential(double exponent) {
    // Search guidance still follows the InstantGR/ISPD-style exponential
    // overflow potential around capacity, but with a FastRoute-style adaptive
    // congestion multiplier.  Keep a linear tail after the exponential knee so
    // very hot edges remain increasingly expensive without producing inf/nan.
    const double kExpTailKnee = 30.0;
    if (exponent <= kExpTailKnee)
        return hostFastExpf((float)exponent);
    const double knee_value = hostFastExpf((float)kExpTailKnee);
    return knee_value * (1.0 + exponent - kExpTailKnee);
}

inline double of_cost_scaled(float capacity, float demand) {
    const double congestion_scale = max(1.0, (double)of_cost_scale);
    if(capacity > 0.001) {
        double exponent = 0.5 * congestion_scale * ((double)demand - (double)capacity);
        return scaled_overflow_exp_potential(exponent);
    }
    if(demand > 0)
        return scaled_overflow_exp_potential(1.5 * congestion_scale * (double)demand);
    return 0;
}

inline bool is_routable_wire_edge(int l, int x, int y) {
    int dir = l & 1 ^ DIR;
    return (dir == 0 && x + 1 < layer_X[l]) || (dir == 1 && y + 1 < layer_Y[l]);
}

inline double negotiated_history_penalty(int idx, int l, int x, int y) {
    if (!NEGOTIATED_CONGESTION_ENABLED || history_cost == nullptr) return 0.0;
    if (!is_routable_wire_edge(l, x, y)) return 0.0;
    return history_cost[idx] * unit_length_short_costs[l];
}

inline double layer0_overflow_multiplier(int l, float cap, float dem_after) {
    if (l < 0) return 1.0;
    if (cap <= 1e-3f) {
        if (dem_after <= 0.0f) return 1.0;
        if (l == 0) return 7.0;
        if (l == 1) return 2.5;
        return 1.0;
    }
    float ov = dem_after - cap;
    if (ov <= 0.0f) {
        if (l == 0) return 1.15;
        if (l == 1) return 1.05;
        return 1.0;
    }
    float ratio = ov / (cap + 1e-3f);
    if (l == 0) return 3.0 + min(6.0f, 4.0f * ratio);
    if (l == 1) return 1.5 + min(2.0f, 1.2f * ratio);
    if (l == 2) return 1.5 + min(1.0f, 0.8f * ratio);
    return 1.0 + min(0.5f, 0.3f * ratio);
}

inline float layer0_overflow_ratio_at_idx(int idx) {
    float cap = capacity[idx];
    float dem = demand[idx];
    if (cap <= 1e-3f) return dem > 0.0f ? 1.0f : 0.0f;
    float ov = dem - cap;
    if (ov <= 0.0f) return 0.0f;
    return ov / (cap + 1e-3f);
}

inline double layer0_via_escape_bonus(int l, int idx) {
    if (l < 0 || idx < 0) return 0.0;
    float ratio = layer0_overflow_ratio_at_idx(idx);
    if (l == 0) {
        double bonus = unit_via_cost * (0.25 + min(0.75f, ratio));
        return min(unit_via_cost * 0.90, bonus);
    }
    if (l == 1 && ratio > 0.10f) {
        double bonus = unit_via_cost * min(0.25f, 0.5f * ratio);
        return min(unit_via_cost * 0.25, bonus);
    }
    return 0.0;
}

inline float layer0_edge_bias(int l, int edge_len) {
    if (edge_len <= 0) return 0.0f;
    if (l == 0) return 0.35f * unit_length_wire_cost * edge_len;
    if (l == 1) return 0.10f * unit_length_wire_cost * edge_len;
    return 0.0f;
}

inline double incremental_of_cost(int l, int x, int y, double incre_demand) {
    int idx = IDX(l, x, y);
    double base = (of_cost_scaled(capacity[idx], demand[idx] + incre_demand) - of_cost_scaled(capacity[idx], demand[idx])) * unit_length_short_costs[l];
    base *= layer0_overflow_multiplier(l, capacity[idx], demand[idx] + incre_demand);
    base += negotiated_history_penalty(idx, l, x, y);
    return min(1e12, base);
}
static inline void update_wcost_ispd24() {
    int idx = hostCurrentWorkItemIndex();
    if(idx >= TOTAL_GRID_SIZE) return;
    GridCoord _gc = IDX_decode(idx); int l = _gc.l, x = _gc.x, y = _gc.y, dir = l & 1 ^ DIR;
    wcost[idx] = incremental_of_cost(l, x, y, 1);
    if(dir == 0 && x + 1 < layer_X[l]) wcost[idx] += unit_length_wire_cost * x_edge_len[x] + layer0_edge_bias(l, x_edge_len[x]);
    if(dir == 1 && y + 1 < layer_Y[l]) wcost[idx] += unit_length_wire_cost * y_edge_len[y] + layer0_edge_bias(l, y_edge_len[y]);
}



const double via_weight = 1;
inline void update_single_vcost_ispd24(int l, int x, int y) {
    int idx = IDX(l, x, y);
    if (!isLegalTransition(l, l + 1)) {
        vcost[idx] = INF;
        return;
    }
    if(l & 1 ^ DIR) {
        if(y == 0)
            vcost[idx] = incremental_of_cost(l, x, y, 1);
        else if(y == layer_Y[l] - 1)
            vcost[idx] = incremental_of_cost(l, x, y - 1, 1);
        else
            vcost[idx] = incremental_of_cost(l, x, y, 0.5) + incremental_of_cost(l, x, y - 1, 0.5);
    } else {
        if(x == 0)
            vcost[idx] = incremental_of_cost(l, x, y, 1);
        else if(x == layer_X[l] - 1)
            vcost[idx] = incremental_of_cost(l, x - 1, y, 1);
        else
            vcost[idx] = incremental_of_cost(l, x, y, 0.5) + incremental_of_cost(l, x - 1, y, 0.5);
    }
    vcost[idx] += unit_via_cost + getTransitionPenalty(l, l + 1);
    vcost[idx] = max(0.0f, vcost[idx] - (float)layer0_via_escape_bonus(l, idx));
}


template <typename SourceT, typename DestinationT>
static inline void compute_track_prefix_cpu(const SourceT *source,
                                            DestinationT *destination,
                                            bool in_place) {
#if defined(_OPENMP)
    const int worker_count = max(1, min(MYGR_CPU_THREAD_LIMIT,
                                       omp_get_max_threads()));
#pragma omp parallel for schedule(static) num_threads(worker_count) if(worker_count > 1)
#endif
    for (int track = 0; track < all_track_cnt; ++track) {
        int l = idx2track[track] / XY;
        if (l < 0 || l >= L) continue;
        if ((l & 1) ^ DIR) {
            int x = idx2track[track] % XY;
            if (x < 0 || x >= layer_X[l]) continue;
            DestinationT prefix = 0;
            for (int y = 0; y < layer_Y[l]; ++y) {
                int idx = IDX(l, x, y);
                SourceT value = source[idx];
                destination[idx] = prefix;
                if (y + 1 < layer_Y[l])
                    prefix += static_cast<DestinationT>(value);
            }
        } else {
            int y = idx2track[track] % XY;
            if (y < 0 || y >= layer_Y[l]) continue;
            DestinationT prefix = 0;
            for (int x = 0; x < layer_X[l]; ++x) {
                int idx = IDX(l, x, y);
                SourceT value = source[idx];
                destination[idx] = prefix;
                if (x + 1 < layer_X[l])
                    prefix += static_cast<DestinationT>(value);
            }
        }
    }
    (void)in_place;
}

static inline void compute_presum_general_cpu(int *to_sum) {
    compute_track_prefix_cpu(to_sum, to_sum, true);
}

static inline void update_vcost_ispd24() {
    int idx = hostCurrentWorkItemIndex();
    if(idx < TOTAL_GRID_SIZE) { GridCoord _gc = IDX_decode(idx); update_single_vcost_ispd24(_gc.l, _gc.x, _gc.y); }
}

inline void atomic_add_unit_demand_wire_segment(int l, int minx, int maxx, int miny, int maxy, int stamp, int K = 1) {
    assert(minx == maxx || miny == maxy);

    hostAtomicAdd(pre_demand + IDX(l, minx, miny), K);
    if(minx == maxx) {
        hostAtomicAdd(pre_demand + IDX(l, minx, maxy), -K);
        timestamp[IDX(l, minx, maxy)] = stamp;
    }
    if(miny == maxy) {
        hostAtomicAdd(pre_demand + IDX(l, maxx, miny), -K);
        timestamp[IDX(l, maxx, miny)] = stamp;
    }
}

static inline void commit_all_edge(int stamp) {
    int idx = hostCurrentWorkItemIndex();
    if(idx >= TOTAL_GRID_SIZE) return;
    GridCoord _gc = IDX_decode(idx); int l = _gc.l, x = _gc.x, y = _gc.y;
    if((l & 1 ^ DIR) == 0 && x + 1 < layer_X[l] && pre_demand[IDX(l, x + 1, y)] > 0) {
        demand[IDX(l, x, y)] += pre_demand[IDX(l, x + 1, y)];
        timestamp[IDX(l, x, y)] = stamp;
        hostAtomicAdd(&total_wirelength, pre_demand[IDX(l, x + 1, y)] * x_edge_len[x]);
    }
    if((l & 1 ^ DIR) == 1 && y + 1 < layer_Y[l] && pre_demand[IDX(l, x, y + 1)] > 0) {
        demand[IDX(l, x, y)] += pre_demand[IDX(l, x, y + 1)];
        timestamp[IDX(l, x, y)] = stamp;
        hostAtomicAdd(&total_wirelength, pre_demand[IDX(l, x, y + 1)] * y_edge_len[y]);
    }
}
void batch_wire_update(int stamp) {
    compute_presum_general_cpu(pre_demand);
    hostLaunch1D(static_cast<size_t>(TOTAL_GRID_SIZE),
                       commit_all_edge, stamp);
    CHECK_HOST_RUNTIME(hostMemset(pre_demand, 0, sizeof(int) * TOTAL_GRID_SIZE));
}


void update_cost_ispd24() {
    hostLaunch1D(static_cast<size_t>(TOTAL_GRID_SIZE),
                       update_wcost_ispd24);
    hostLaunch1D(static_cast<size_t>(TOTAL_GRID_SIZE),
                       update_vcost_ispd24);
}

} // namespace graph

namespace graph {

static inline void compute_tcost_presum_cpu() {
    compute_track_prefix_cpu(tcost, tcost_presum, false);
}

static inline void compute_presum_cpu() {
    compute_track_prefix_cpu(wcost, presum, false);
}

static inline void update_negotiated_history_cost() {
    int idx = hostCurrentWorkItemIndex();
    if(idx >= TOTAL_GRID_SIZE || history_cost == nullptr) return;
    GridCoord gc = IDX_decode(idx);
    int l = gc.l, x = gc.x, y = gc.y;
    if (!is_routable_wire_edge(l, x, y)) {
        history_cost[idx] = 0.0f;
        return;
    }
    float cap = capacity[idx];
    float dem = demand[idx];
    float ov = dem - cap;
    float old_cost = history_cost[idx];
    if (ov > 0.001f) {
        float ratio = (cap > 1e-3f) ? ov / (cap + 1e-3f) : ov;
        float inc = 0.35f * (0.25f + min(10.0f, ov) + min(4.0f, ratio));
        history_cost[idx] = min(500.0f, old_cost + inc);
    } else if (cap > 1e-3f && dem > 0.92f * cap) {
        float ratio = (dem / (cap + 1e-3f)) - 0.95f;
        float inc = 0.04f * min(1.0f, max(0.0f, ratio * 10.0f));
        history_cost[idx] = min(500.0f, old_cost + inc);
    } else {
        history_cost[idx] = old_cost * 0.995f;
    }
}

static inline void commit_wire_demand(int net_cnt, int net_offset, int stamp, int K = 1) {
    int net_id = hostCurrentWorkItemIndex();
    if(net_id >= net_cnt) return;
    net_id = net_ids[net_id + net_offset];
    int *net_routes = routes + pin_acc_num[net_id] * ROUTE_PER_PIN;
    unsigned char * net_routes_demand = routes_demand + pin_acc_num[net_id] * ROUTE_PER_PIN;
    int pin_cnt = pin_acc_num[net_id + 1] - pin_acc_num[net_id];
    int hi = net_routes_scan_limit(net_routes, pin_cnt);
    double wirelength = 0;
    for(int i = 1; i + 1 < hi; i += 2) {
        int p0 = net_routes[i], p1 = net_routes[i + 1];
        if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE || p1 >= TOTAL_GRID_SIZE) continue;
        if(IDX_layer(p0) != IDX_layer(p1)) continue;
        int demand_factor = net_routes_demand[i] * K;
        if (demand_factor == 0) continue;
        GridCoord _r0 = IDX_decode(p0), _r1 = IDX_decode(p1);
        int l = _r0.l;
        int x0 = _r0.x, y0 = _r0.y;
        int x1 = _r1.x, y1 = _r1.y;
        wirelength = 0;
        if (l < 0 || l >= L) continue;
        if (!IDX_in_bounds(l, x0, y0) || !IDX_in_bounds(l, x1, y1)) continue;
        if(x0 < x1) for(int x = x0; x < x1; x++) if(IDX_in_bounds(l, x, y0)) hostAtomicAdd(demand + IDX(l, x, y0), demand_factor), wirelength += x_edge_len[x], timestamp[IDX(l, x, y0)] = stamp;
        if(x1 < x0) for(int x = x1; x < x0; x++) if(IDX_in_bounds(l, x, y0)) hostAtomicAdd(demand + IDX(l, x, y0), demand_factor), wirelength += x_edge_len[x], timestamp[IDX(l, x, y0)] = stamp;
        if(y0 < y1) for(int y = y0; y < y1; y++) if(IDX_in_bounds(l, x0, y)) hostAtomicAdd(demand + IDX(l, x0, y), demand_factor), wirelength += y_edge_len[y], timestamp[IDX(l, x0, y)] = stamp;
        if(y1 < y0) for(int y = y1; y < y0; y++) if(IDX_in_bounds(l, x0, y)) hostAtomicAdd(demand + IDX(l, x0, y), demand_factor), wirelength += y_edge_len[y], timestamp[IDX(l, x0, y)] = stamp;
        timestamp[IDX(l, x0, y0)] = timestamp[IDX(l, x0, y1)] = timestamp[IDX(l, x1, y0)] = timestamp[IDX(l, x1, y1)] = stamp;
        hostAtomicAdd(&total_wirelength, wirelength * demand_factor);
    }
}

inline void commit_hbt_area_demand_half_host(
    int lower_l,
    int lower_x,
    int lower_y,
    int upper_l,
    int upper_x,
    int upper_y,
    int stamp,
    int demand_factor) {
    if (demand_factor == 0) return;
    if (lower_l < 0 || upper_l < 0 || lower_l >= L || upper_l >= L)
        return;
    if (!IDX_in_bounds(lower_l, lower_x, lower_y) ||
        !IDX_in_bounds(upper_l, upper_x, upper_y))
        return;
    float half_demand = 0.5f * (float)demand_factor;
    int lower_idx = IDX(lower_l, lower_x, lower_y);
    int upper_idx = IDX(upper_l, upper_x, upper_y);
    if (timestamp[lower_idx] < stamp) {
        hostAtomicAdd(demand + lower_idx, half_demand);
        timestamp[lower_idx] = stamp;
    }
    if (timestamp[upper_idx] < stamp) {
        hostAtomicAdd(demand + upper_idx, half_demand);
        timestamp[upper_idx] = stamp;
    }
}

static inline void commit_via_demand(int net_cnt, int net_offset, int stamp, int K = 1) {
    int net_id = hostCurrentWorkItemIndex();
    if(net_id >= net_cnt) return;
    net_id = net_ids[net_id + net_offset];
    const bool fastroute_wire_demand_only =
        three_d_enabled && three_d_layer_to_die != nullptr;
    int *net_routes = routes + pin_acc_num[net_id] * ROUTE_PER_PIN;
    unsigned char * net_routes_demand = routes_demand + pin_acc_num[net_id] * ROUTE_PER_PIN;
    int pin_cnt = pin_acc_num[net_id + 1] - pin_acc_num[net_id];
    int hi = net_routes_scan_limit(net_routes, pin_cnt);
    for(int i = 1; i + 1 < hi; i += 2) {
        int p0 = net_routes[i], p1 = net_routes[i + 1];
        if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE || p1 >= TOTAL_GRID_SIZE) continue;
        if(IDX_layer(p0) == IDX_layer(p1)) continue;
        int demand_factor = net_routes_demand[i] * K;
        if (demand_factor == 0) continue;
        GridCoord _r0 = IDX_decode(p0), _r1 = IDX_decode(p1);
        int x = _r0.x, y = _r0.y, l0 = _r0.l, l1 = _r1.l;
        int minl = min(l0, l1), maxl = max(l0, l1);
        if (l0 < 0 || l0 >= L || l1 < 0 || l1 >= L) continue;
        if ((_r0.x != _r1.x || _r0.y != _r1.y)) {
            if (maxl != minl + 1 || !isDieCrossingAdjacent(minl, maxl)) continue;
            int lower_x = (l0 == minl) ? _r0.x : _r1.x;
            int lower_y = (l0 == minl) ? _r0.y : _r1.y;
            int upper_x = (l0 == minl) ? _r1.x : _r0.x;
            int upper_y = (l0 == minl) ? _r1.y : _r0.y;
            if (!isLegalOffsetHBTEdge(minl, lower_x, lower_y, upper_x, upper_y)) continue;
            if (!pairedHBTAssignmentMatchesNet(net_id, minl, lower_x, lower_y,
                                              upper_x, upper_y))
                continue;
            if (three_d_hbt_total > 0) {
                int delta = demand_factor;
                if (delta > 0) {
                    int prev = hostAtomicAdd(&three_d_hbt_used_count, delta);
                    if (!canAffordHBT(prev, delta)) {
                        hostAtomicSub(&three_d_hbt_used_count, delta);
                        continue;
                    }
                } else if (delta < 0) {
                    int prev = hostAtomicAdd(&three_d_hbt_used_count, delta);
                    if (prev + delta < three_d_hbt_fixed_count)
                        hostAtomicAdd(&three_d_hbt_used_count,
                                      three_d_hbt_fixed_count -
                                          (prev + delta));
                }
            }
            if (three_d_hbt_edge_demand != nullptr)
                hostAtomicAdd(three_d_hbt_edge_demand + IDX(minl, lower_x, lower_y),
                          (float)demand_factor);
            hostAtomicAdd(&total_via_count, demand_factor);
            if (!fastroute_wire_demand_only) {
                commit_hbt_area_demand_half_host(
                    minl, lower_x, lower_y, maxl, upper_x, upper_y, stamp,
                    demand_factor);
            }
            continue;
        }
        if (!isLegalLayerIntervalUnified(minl, maxl)) continue;
        if (!pairedHBTSameCoordIntervalPermittedForNet(net_id, minl, maxl, x, y))
            continue;
        bool via_in_bounds = true;
        for (int l = minl; l <= maxl; l++) {
            if (!IDX_in_bounds(l, x, y)) {
                via_in_bounds = false;
                break;
            }
        }
        if (!via_in_bounds) continue;
        int die_hbt_steps = hbtCostIfTraverseDie(minl, maxl);
        if (die_hbt_steps > 0 && three_d_hbt_total > 0) {
            int delta = die_hbt_steps * demand_factor;
            if (delta > 0) {
                int prev = hostAtomicAdd(&three_d_hbt_used_count, delta);
                if (!canAffordHBT(prev, delta)) {
                    hostAtomicSub(&three_d_hbt_used_count, delta);
                    continue;
                }
            } else if (delta < 0) {
                int prev = hostAtomicAdd(&three_d_hbt_used_count, delta);
                if (prev + delta < three_d_hbt_fixed_count) {
                    // A movable-route rip-up must not release input HBTs.
                    hostAtomicAdd(&three_d_hbt_used_count,
                                  three_d_hbt_fixed_count - (prev + delta));
                }
            }
        }
        if (die_hbt_steps > 0 && three_d_hbt_edge_demand != nullptr) {
            for (int l = minl; l < maxl; ++l) {
                if (isLegalHBTEdge(l, x, y))
                    hostAtomicAdd(three_d_hbt_edge_demand + IDX(l, x, y), (float)demand_factor);
            }
        }
        hostAtomicAdd(&total_via_count, (maxl - minl) * demand_factor);
        for(int l = minl; l < maxl; l++) {
            if (isDieCrossingAdjacent(l, l + 1)) {
                if (!fastroute_wire_demand_only &&
                    isLegalOffsetHBTEdge(l, x, y, x, y)) {
                    commit_hbt_area_demand_half_host(
                        l, x, y, l + 1, x, y, stamp, demand_factor);
                }
                continue;
            }
            if (fastroute_wire_demand_only) continue;
            if(!(IDX_in_bounds(l, x, y) && timestamp[IDX(l, x, y)] < stamp)) continue;
            if(l & 1 ^ DIR) {
                if(y == 0)
                    hostAtomicAdd(demand + IDX(l, x, y), demand_factor);
                else if(y == layer_Y[l] - 1)
                    hostAtomicAdd(demand + IDX(l, x, y - 1), demand_factor);
                else {
                    hostAtomicAdd(demand + IDX(l, x, y - 1), 0.5 * demand_factor);
                    hostAtomicAdd(demand + IDX(l, x, y), 0.5 * demand_factor);
                }
            } else {
                if(x == 0) {
                    hostAtomicAdd(demand + IDX(l, x, y), demand_factor);
                }
                else if(x == layer_X[l] - 1)
                    hostAtomicAdd(demand + IDX(l, x - 1, y), demand_factor);
                else {
                    hostAtomicAdd(demand + IDX(l, x - 1, y), 0.5 * demand_factor);
                    hostAtomicAdd(demand + IDX(l, x, y), 0.5 * demand_factor);
                }
            }
        }
    }
}

} // namespace graph



#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>
#include <queue>
#include <unordered_set>
#include <utility>
#include <vector>

namespace f3dgr {

struct PlanarPoint {
    int x = 0;
    int y = 0;
};

struct ManhattanOptimalRegion {
    int x_lo = 0;
    int x_hi = 0;
    int y_lo = 0;
    int y_hi = 0;
    bool valid = false;
};

struct H3dTreeOptimalRegionInput {
    std::vector<std::vector<int>> adjacency;
    std::vector<PlanarPoint> node_points;
    // Fixed nodes are physical pins or fixed branch boundaries.  Following
    // H3D's BFS forest construction, they must be leaves of this rooted tree;
    // movable Steiner nodes are internal nodes.
    std::vector<unsigned char> fixed;
    int root = -1;
};

struct H3dTreeOptimalRegionResult {
    bool valid = false;
    std::vector<int> parent;
    std::vector<int> order;
    std::vector<ManhattanOptimalRegion> regions;
    std::vector<PlanarPoint> placement;
    long long wirelength = 0;
};

inline std::pair<int, int> h3dMedianIntervalFromChildIntervals(
    const std::vector<std::pair<int, int>>& intervals) {
    if (intervals.empty()) return {0, 0};
    std::vector<int> boundaries;
    boundaries.reserve(2 * intervals.size());
    for (const auto& interval : intervals) {
        boundaries.push_back(std::min(interval.first, interval.second));
        boundaries.push_back(std::max(interval.first, interval.second));
    }
    std::sort(boundaries.begin(), boundaries.end());
    const std::size_t child_count = intervals.size();
    return {boundaries[child_count - 1], boundaries[child_count]};
}

// Equation (6) in H3D: child optimal intervals are propagated bottom-up.
// A deterministic top-down trace then chooses, inside each optimal interval,
// the point closest to its parent.  This is different from taking one median
// over all terminals unless the topology is a single star.
inline H3dTreeOptimalRegionResult computeH3dTreeOptimalRegions(
    const H3dTreeOptimalRegionInput& input) {
    H3dTreeOptimalRegionResult out;
    const int node_count = static_cast<int>(input.adjacency.size());
    if (node_count <= 0 || input.root < 0 || input.root >= node_count ||
        static_cast<int>(input.node_points.size()) != node_count ||
        static_cast<int>(input.fixed.size()) != node_count) {
        return out;
    }

    out.parent.assign(node_count, -2);
    out.order.reserve(node_count);
    std::queue<int> queue;
    out.parent[input.root] = -1;
    queue.push(input.root);
    while (!queue.empty()) {
        const int node = queue.front();
        queue.pop();
        out.order.push_back(node);
        int child_count = 0;
        for (int neighbor : input.adjacency[node]) {
            if (neighbor < 0 || neighbor >= node_count || neighbor == node)
                return H3dTreeOptimalRegionResult{};
            if (neighbor == out.parent[node]) continue;
            if (out.parent[neighbor] != -2)
                return H3dTreeOptimalRegionResult{};
            out.parent[neighbor] = node;
            queue.push(neighbor);
            ++child_count;
        }
        // H3D splits the traversal when it reaches a pin.  Therefore a fixed
        // pin appearing as an internal node means the caller has not produced
        // the required BFS forest.
        if (input.fixed[node] && child_count > 0)
            return H3dTreeOptimalRegionResult{};
    }
    if (static_cast<int>(out.order.size()) != node_count) return out;

    out.regions.assign(node_count, ManhattanOptimalRegion{});
    for (auto it = out.order.rbegin(); it != out.order.rend(); ++it) {
        const int node = *it;
        std::vector<std::pair<int, int>> x_intervals;
        std::vector<std::pair<int, int>> y_intervals;
        for (int neighbor : input.adjacency[node]) {
            if (out.parent[neighbor] != node) continue;
            const ManhattanOptimalRegion& child = out.regions[neighbor];
            if (!child.valid) return H3dTreeOptimalRegionResult{};
            x_intervals.push_back({child.x_lo, child.x_hi});
            y_intervals.push_back({child.y_lo, child.y_hi});
        }
        ManhattanOptimalRegion region;
        if (x_intervals.empty()) {
            if (!input.fixed[node]) return H3dTreeOptimalRegionResult{};
            region.x_lo = region.x_hi = input.node_points[node].x;
            region.y_lo = region.y_hi = input.node_points[node].y;
        } else {
            const auto x = h3dMedianIntervalFromChildIntervals(x_intervals);
            const auto y = h3dMedianIntervalFromChildIntervals(y_intervals);
            region.x_lo = x.first;
            region.x_hi = x.second;
            region.y_lo = y.first;
            region.y_hi = y.second;
        }
        region.valid = true;
        out.regions[node] = region;
    }

    auto clamp_to_interval = [](int value, int lo, int hi) {
        return std::max(lo, std::min(hi, value));
    };
    out.placement.assign(node_count, PlanarPoint{});
    const ManhattanOptimalRegion& root_region = out.regions[input.root];
    out.placement[input.root] = {root_region.x_lo, root_region.y_lo};
    for (int node : out.order) {
        if (node == input.root) continue;
        const int parent = out.parent[node];
        if (parent < 0) return H3dTreeOptimalRegionResult{};
        const ManhattanOptimalRegion& region = out.regions[node];
        out.placement[node] = {
            clamp_to_interval(out.placement[parent].x,
                              region.x_lo, region.x_hi),
            clamp_to_interval(out.placement[parent].y,
                              region.y_lo, region.y_hi)};
    }
    for (int node = 0; node < node_count; ++node) {
        const int parent = out.parent[node];
        if (parent < 0) continue;
        out.wirelength +=
            std::llabs(static_cast<long long>(out.placement[node].x) -
                       out.placement[parent].x) +
            std::llabs(static_cast<long long>(out.placement[node].y) -
                       out.placement[parent].y);
    }
    out.valid = true;
    return out;
}

// For an independent rectilinear attachment point, the minimizers of the sum
// of L1 distances form the Cartesian product of the median x/y intervals.
inline ManhattanOptimalRegion manhattanOptimalRegion(
    const std::vector<PlanarPoint>& terminals) {
    ManhattanOptimalRegion region;
    if (terminals.empty()) return region;
    std::vector<int> xs;
    std::vector<int> ys;
    xs.reserve(terminals.size());
    ys.reserve(terminals.size());
    for (const PlanarPoint& terminal : terminals) {
        xs.push_back(terminal.x);
        ys.push_back(terminal.y);
    }
    std::sort(xs.begin(), xs.end());
    std::sort(ys.begin(), ys.end());
    const std::size_t lower = (terminals.size() - 1) / 2;
    const std::size_t upper = terminals.size() / 2;
    region.x_lo = xs[lower];
    region.x_hi = xs[upper];
    region.y_lo = ys[lower];
    region.y_hi = ys[upper];
    region.valid = true;
    return region;
}

inline int manhattanDistanceToRegion(
    const PlanarPoint& point,
    const ManhattanOptimalRegion& region) {
    if (!region.valid) return std::numeric_limits<int>::max();
    const int dx = point.x < region.x_lo
        ? region.x_lo - point.x
        : (point.x > region.x_hi ? point.x - region.x_hi : 0);
    const int dy = point.y < region.y_lo
        ? region.y_lo - point.y
        : (point.y > region.y_hi ? point.y - region.y_hi : 0);
    return dx + dy;
}

struct OptimalRegionHbtSite {
    int site_id = -1;
    int lower_node = -1;
    int upper_node = -1;
    int lower_die = -1;
    int upper_die = -1;
    PlanarPoint lower_point;
    PlanarPoint upper_point;
    double capacity = 0.0;
    double demand = 0.0;
    double resource_price = 0.0;
    // Demand belonging to the route patch being replaced is available to the
    // same candidate and must not make its current legal HBT site look full.
    double releasable_demand = 0.0;
};

struct OptimalRegionHbtPair {
    int first_site_id = -1;
    int second_site_id = -1;
    int first_node_on_route_die = -1;
    int first_node_on_borrowed_die = -1;
    int second_node_on_route_die = -1;
    int second_node_on_borrowed_die = -1;
    int borrowed_die = -1;
    double score = std::numeric_limits<double>::infinity();
};

struct OptimalRegionHbtPolicy {
    double borrowed_wire_weight = 1.0;
    double endpoint_attachment_weight = 1.0;
    double resource_price_weight = 1.0;
    double capacity_tolerance = 1.0e-9;
    int max_pairs = 8;
    int max_sites_per_region = 32;
};

// Optimal-region anchors are an ordered pair: role 0 enters the borrowed die
// and role 1 returns to the route die.  The two HBTs observed on an existing
// physical route have no pair identity and may be combined as a bounded
// fallback, but such an anchor must never be mixed with half of an optimal
// pair.  Abstract planner seeds are deliberately excluded from this API.
inline bool optimalRegionPairBindingCompatible(
    int first_pair_id,
    int first_role,
    int second_pair_id,
    int second_role) {
    const bool first_observed = first_pair_id < 0;
    const bool second_observed = second_pair_id < 0;
    if (first_observed || second_observed)
        return first_observed && second_observed;
    return first_pair_id == second_pair_id &&
           first_role == 0 && second_role == 1;
}

inline bool siteConnectsRouteDie(
    const OptimalRegionHbtSite& site,
    int route_die,
    int& borrowed_die,
    int& route_node,
    int& borrowed_node,
    PlanarPoint& route_point,
    PlanarPoint& borrowed_point) {
    if (site.lower_die == route_die && site.upper_die != route_die) {
        borrowed_die = site.upper_die;
        route_node = site.lower_node;
        borrowed_node = site.upper_node;
        route_point = site.lower_point;
        borrowed_point = site.upper_point;
        return borrowed_die >= 0;
    }
    if (site.upper_die == route_die && site.lower_die != route_die) {
        borrowed_die = site.lower_die;
        route_node = site.upper_node;
        borrowed_node = site.lower_node;
        route_point = site.upper_point;
        borrowed_point = site.lower_point;
        return borrowed_die >= 0;
    }
    return false;
}

inline std::vector<OptimalRegionHbtPair> selectOptimalRegionHbtPairs(
    const ManhattanOptimalRegion& first_region,
    const ManhattanOptimalRegion& second_region,
    int route_die,
    const std::vector<OptimalRegionHbtSite>& sites,
    double demand_factor,
    const OptimalRegionHbtPolicy& policy = {}) {
    std::vector<OptimalRegionHbtPair> candidates;
    if (!first_region.valid || !second_region.valid || route_die < 0 ||
        !std::isfinite(demand_factor) || demand_factor <= 0.0 ||
        policy.max_pairs <= 0)
        return candidates;

    struct RegionSiteCandidate {
        std::size_t site_index = 0;
        int borrowed_die = -1;
        int route_node = -1;
        int borrowed_node = -1;
        PlanarPoint route_point;
        PlanarPoint borrowed_point;
        int region_distance = 0;
        int direction_bucket = 0;
    };
    auto collect_region_sites = [&] (
        const ManhattanOptimalRegion& region) {
        std::vector<RegionSiteCandidate> inside;
        std::vector<RegionSiteCandidate> directional;
        std::vector<int> best_direction_index(9, -1);
        for (std::size_t site_index = 0; site_index < sites.size();
             ++site_index) {
            const OptimalRegionHbtSite& site = sites[site_index];
            const double effective_demand = std::max(
                0.0, site.demand - std::max(0.0, site.releasable_demand));
            if (site.site_id < 0 ||
                site.capacity <= policy.capacity_tolerance ||
                effective_demand + demand_factor >
                    site.capacity + policy.capacity_tolerance)
                continue;
            RegionSiteCandidate candidate;
            candidate.site_index = site_index;
            if (!siteConnectsRouteDie(
                    site, route_die, candidate.borrowed_die,
                    candidate.route_node, candidate.borrowed_node,
                    candidate.route_point, candidate.borrowed_point))
                continue;
            candidate.region_distance =
                manhattanDistanceToRegion(candidate.route_point, region);
            int dx = candidate.route_point.x < region.x_lo
                ? -1 : (candidate.route_point.x > region.x_hi ? 1 : 0);
            int dy = candidate.route_point.y < region.y_lo
                ? -1 : (candidate.route_point.y > region.y_hi ? 1 : 0);
            candidate.direction_bucket = (dx + 1) * 3 + (dy + 1);
            if (candidate.region_distance == 0) {
                inside.push_back(candidate);
                continue;
            }
            const int bucket = candidate.direction_bucket;
            int& best = best_direction_index[bucket];
            auto better = [&] (const RegionSiteCandidate& lhs,
                               const RegionSiteCandidate& rhs) {
                const auto& lhs_site = sites[lhs.site_index];
                const auto& rhs_site = sites[rhs.site_index];
                return std::tie(lhs.region_distance,
                                lhs_site.resource_price,
                                lhs_site.site_id) <
                       std::tie(rhs.region_distance,
                                rhs_site.resource_price,
                                rhs_site.site_id);
            };
            if (best < 0 || better(candidate, directional[best])) {
                if (best < 0) {
                    best = static_cast<int>(directional.size());
                    directional.push_back(candidate);
                } else {
                    directional[best] = candidate;
                }
            }
        }
        auto better = [&] (const RegionSiteCandidate& lhs,
                           const RegionSiteCandidate& rhs) {
            const auto& lhs_site = sites[lhs.site_index];
            const auto& rhs_site = sites[rhs.site_index];
            return std::tie(lhs.region_distance, lhs_site.resource_price,
                            lhs_site.site_id) <
                   std::tie(rhs.region_distance, rhs_site.resource_price,
                            rhs_site.site_id);
        };
        std::sort(inside.begin(), inside.end(), better);
        std::sort(directional.begin(), directional.end(), better);
        inside.insert(inside.end(), directional.begin(), directional.end());
        const int limit = std::max(1, policy.max_sites_per_region);
        if (static_cast<int>(inside.size()) > limit) inside.resize(limit);
        return inside;
    };

    const std::vector<RegionSiteCandidate> first_sites =
        collect_region_sites(first_region);
    const std::vector<RegionSiteCandidate> second_sites =
        collect_region_sites(second_region);

    for (const RegionSiteCandidate& first_candidate : first_sites) {
        const std::size_t first_index = first_candidate.site_index;
        const OptimalRegionHbtSite& first = sites[first_index];
        for (const RegionSiteCandidate& second_candidate : second_sites) {
            const std::size_t second_index = second_candidate.site_index;
            if (second_index == first_index) continue;
            const OptimalRegionHbtSite& second = sites[second_index];
            if (second_candidate.borrowed_die !=
                first_candidate.borrowed_die)
                continue;

            const int first_attach = first_candidate.region_distance;
            const int second_attach = second_candidate.region_distance;
            const int borrowed_wire =
                std::abs(first_candidate.borrowed_point.x -
                         second_candidate.borrowed_point.x) +
                std::abs(first_candidate.borrowed_point.y -
                         second_candidate.borrowed_point.y);
            const double score =
                policy.endpoint_attachment_weight *
                    static_cast<double>(first_attach + second_attach) +
                policy.borrowed_wire_weight *
                    static_cast<double>(borrowed_wire) +
                policy.resource_price_weight *
                    (first.resource_price + second.resource_price);
            if (!std::isfinite(score)) continue;
            candidates.push_back(
                {first.site_id, second.site_id,
                 first_candidate.route_node,
                 first_candidate.borrowed_node,
                 second_candidate.route_node,
                 second_candidate.borrowed_node,
                 first_candidate.borrowed_die, score});
        }
    }

    std::sort(candidates.begin(), candidates.end(),
              [](const OptimalRegionHbtPair& lhs,
                 const OptimalRegionHbtPair& rhs) {
                  if (std::abs(lhs.score - rhs.score) > 1.0e-12)
                      return lhs.score < rhs.score;
                  return std::tie(lhs.first_site_id, lhs.second_site_id,
                                  lhs.borrowed_die) <
                         std::tie(rhs.first_site_id, rhs.second_site_id,
                                  rhs.borrowed_die);
              });

    std::vector<OptimalRegionHbtPair> selected;
    selected.reserve(std::min<std::size_t>(
        candidates.size(), static_cast<std::size_t>(policy.max_pairs)));
    std::unordered_set<unsigned long long> seen;
    for (const OptimalRegionHbtPair& candidate : candidates) {
        const unsigned int lo = static_cast<unsigned int>(
            std::min(candidate.first_site_id, candidate.second_site_id));
        const unsigned int hi = static_cast<unsigned int>(
            std::max(candidate.first_site_id, candidate.second_site_id));
        const unsigned long long key =
            (static_cast<unsigned long long>(lo) << 32) | hi;
        if (!seen.insert(key).second) continue;
        selected.push_back(candidate);
        if (static_cast<int>(selected.size()) >= policy.max_pairs) break;
    }
    return selected;
}

}  // namespace f3dgr
#endif  // F3DGR_DATABASE_PART_2

#if defined(F3DGR_DATABASE_PART_3)
// ---- moved source boundary: database/graph_3d_shared.hpp ----


#include <map>
#include <utility>
#include <vector>

namespace graph {

struct PhysicalAccessSnapshotCpu {
    bool valid = false;
    f3dgr::PhysicalAccessBucketMetric aggregate;
    std::map<std::pair<int, int>, f3dgr::PhysicalAccessBucketMetric>
        by_die_layer;
};

// Fixed terminal pressure is intentionally independent of route geometry.
// One selected AP per logical pin group enters the ledger; alternative APs are
// choices, not simultaneous demand.  This is rebuilt at stage entry because a
// previous legalization pass may have changed the committed AP.
static inline bool build_physical_pin_access_pressure_cpu(
    vector<double>& pressure) {
    if (TOTAL_GRID_SIZE <= 0) return false;
    pressure.assign(static_cast<size_t>(TOTAL_GRID_SIZE), 0.0);
    for (const auto& net : db::nets) {
        if (!net.pin_access_groups.empty()) {
            for (size_t group_index = 0;
                 group_index < net.pin_access_groups.size(); ++group_index) {
                const auto& group = net.pin_access_groups[group_index];
                int selected = -1;
                if (group_index < net.committed_pin_access.size() &&
                    find(group.begin(), group.end(),
                         net.committed_pin_access[group_index]) != group.end())
                    selected = net.committed_pin_access[group_index];
                else if (group_index < net.preferred_pin_access.size() &&
                         find(group.begin(), group.end(),
                              net.preferred_pin_access[group_index]) !=
                             group.end())
                    selected = net.preferred_pin_access[group_index];
                else if (!group.empty())
                    selected = group.front();
                if (selected < 0) continue;
                int encoded = -1;
                try {
                    encoded = map_db_encoded_pin_to_route_encoded(selected);
                } catch (...) {
                    return false;
                }
                if (encoded < 0 || encoded >= TOTAL_GRID_SIZE) return false;
                pressure[encoded] += 1.0;
            }
            continue;
        }
        for (int selected : net.pins) {
            int encoded = -1;
            try {
                encoded = map_db_encoded_pin_to_route_encoded(selected);
            } catch (...) {
                return false;
            }
            if (encoded < 0 || encoded >= TOTAL_GRID_SIZE) return false;
            pressure[encoded] += 1.0;
        }
    }
    return true;
}

static inline bool physical_access_edge_endpoints_cpu(
    int edge_index,
    int& first_cell,
    int& second_cell) {
    first_cell = -1;
    second_cell = -1;
    if (edge_index < 0 || edge_index >= TOTAL_GRID_SIZE) return false;
    const GridCoord edge = IDX_decode(edge_index);
    if (!IDX_in_bounds(edge.l, edge.x, edge.y)) return false;
    const int direction = full_stack_layer_dir_cpu(edge.l);
    const int next_x = edge.x + (direction == 0 ? 1 : 0);
    const int next_y = edge.y + (direction == 1 ? 1 : 0);
    if (!IDX_in_bounds(edge.l, next_x, next_y)) return false;
    first_cell = edge_index;
    second_cell = IDX(edge.l, next_x, next_y);
    return true;
}

static inline bool physical_access_cell_state_cpu(
    int cell_index,
    const vector<float>& wire_demand,
    const vector<float>& wire_capacity,
    const vector<float>& via_demand,
    const vector<double>& fixed_pin_pressure,
    double& demand_value,
    double& capacity_value) {
    demand_value = 0.0;
    capacity_value = 0.0;
    if (cell_index < 0 || cell_index >= TOTAL_GRID_SIZE ||
        wire_demand.size() != static_cast<size_t>(TOTAL_GRID_SIZE) ||
        wire_capacity.size() != static_cast<size_t>(TOTAL_GRID_SIZE) ||
        via_demand.size() != static_cast<size_t>(TOTAL_GRID_SIZE) ||
        fixed_pin_pressure.size() != static_cast<size_t>(TOTAL_GRID_SIZE))
        return false;
    const GridCoord cell = IDX_decode(cell_index);
    if (!IDX_in_bounds(cell.l, cell.x, cell.y)) return false;
    demand_value = fixed_pin_pressure[cell_index];
    const int direction = full_stack_layer_dir_cpu(cell.l);
    for (int side : {-1, 0}) {
        const int edge_x = cell.x + (direction == 0 ? side : 0);
        const int edge_y = cell.y + (direction == 1 ? side : 0);
        if (!IDX_in_bounds(cell.l, edge_x, edge_y)) continue;
        const int edge_index = IDX(cell.l, edge_x, edge_y);
        int first = -1;
        int second = -1;
        if (!physical_access_edge_endpoints_cpu(
                edge_index, first, second) ||
            (first != cell_index && second != cell_index))
            continue;
        const double edge_demand = wire_demand[edge_index];
        const double edge_capacity = wire_capacity[edge_index];
        if (!std::isfinite(edge_demand) || edge_demand < 0.0 ||
            !std::isfinite(edge_capacity) || edge_capacity < 0.0)
            return false;
        demand_value += 0.5 * edge_demand;
        capacity_value += 0.5 * edge_capacity;
    }
    for (int lower_layer : {cell.l - 1, cell.l}) {
        if (lower_layer < 0 || lower_layer + 1 >= L ||
            !IDX_in_bounds(lower_layer, cell.x, cell.y) ||
            ordinary_via_resource_index_cpu(
                lower_layer, cell.x, cell.y) < 0)
            continue;
        const int via_index = IDX(lower_layer, cell.x, cell.y);
        const double landing_demand = via_demand[via_index];
        if (!std::isfinite(landing_demand) || landing_demand < 0.0)
            return false;
        demand_value += landing_demand;
    }
    return std::isfinite(demand_value) && demand_value >= 0.0 &&
        std::isfinite(capacity_value) && capacity_value >= 0.0;
}

static inline bool append_physical_access_wire_cell_deltas_cpu(
    const vector<pair<int, double>>& wire_deltas,
    map<int, double>& cell_deltas) {
    for (const auto& entry : wire_deltas) {
        if (!std::isfinite(entry.second)) return false;
        int first = -1;
        int second = -1;
        if (!physical_access_edge_endpoints_cpu(
                entry.first, first, second))
            return false;
        cell_deltas[first] += 0.5 * entry.second;
        cell_deltas[second] += 0.5 * entry.second;
    }
    return true;
}

static inline bool append_physical_access_via_cell_deltas_cpu(
    const vector<pair<int, double>>& via_deltas,
    map<int, double>& cell_deltas) {
    for (const auto& entry : via_deltas) {
        if (entry.first < 0 || entry.first >= TOTAL_GRID_SIZE ||
            !std::isfinite(entry.second))
            return false;
        const GridCoord via = IDX_decode(entry.first);
        if (ordinary_via_resource_index_cpu(
                via.l, via.x, via.y) != entry.first ||
            !IDX_in_bounds(via.l + 1, via.x, via.y))
            return false;
        cell_deltas[entry.first] += entry.second;
        cell_deltas[IDX(via.l + 1, via.x, via.y)] += entry.second;
    }
    return true;
}

static inline bool build_physical_access_cell_ledger_cpu(
    const vector<float>& wire_demand,
    const vector<float>& wire_capacity,
    const vector<float>& via_demand,
    const vector<double>& fixed_pin_pressure,
    vector<double>& cell_demand,
    vector<double>& cell_capacity) {
    if (wire_demand.size() != static_cast<size_t>(TOTAL_GRID_SIZE) ||
        wire_capacity.size() != static_cast<size_t>(TOTAL_GRID_SIZE) ||
        via_demand.size() != static_cast<size_t>(TOTAL_GRID_SIZE) ||
        fixed_pin_pressure.size() != static_cast<size_t>(TOTAL_GRID_SIZE))
        return false;
    vector<double> demand(static_cast<size_t>(TOTAL_GRID_SIZE), 0.0);
    vector<double> capacity(static_cast<size_t>(TOTAL_GRID_SIZE), 0.0);
    for (int cell = 0; cell < TOTAL_GRID_SIZE; ++cell) {
        if (!physical_access_cell_state_cpu(
                cell, wire_demand, wire_capacity, via_demand,
                fixed_pin_pressure, demand[cell], capacity[cell]))
            return false;
    }
    cell_demand.swap(demand);
    cell_capacity.swap(capacity);
    return true;
}

static inline bool build_physical_access_cell_deltas_cpu(
    const vector<pair<int, double>>& wire_deltas,
    const vector<pair<int, double>>& via_deltas,
    map<int, double>& cell_deltas) {
    cell_deltas.clear();
    if (!append_physical_access_wire_cell_deltas_cpu(
            wire_deltas, cell_deltas) ||
        !append_physical_access_via_cell_deltas_cpu(
            via_deltas, cell_deltas)) {
        cell_deltas.clear();
        return false;
    }
    for (auto it = cell_deltas.begin(); it != cell_deltas.end();) {
        if (!std::isfinite(it->second)) return false;
        if (fabs(it->second) <= 1.0e-12)
            it = cell_deltas.erase(it);
        else
            ++it;
    }
    return true;
}

// Sparse atomic update for the search ledger.  This is deliberately separate
// from the authoritative wire/via arrays: search may temporarily overlay a
// net rip-up, while publication updates all three ledgers together.
static inline bool apply_physical_access_cell_deltas_cpu(
    const map<int, double>& cell_deltas,
    vector<double>& cell_demand) {
    vector<pair<int, double>> updates;
    updates.reserve(cell_deltas.size());
    for (const auto& entry : cell_deltas) {
        if (entry.first < 0 ||
            entry.first >= static_cast<int>(cell_demand.size()) ||
            !std::isfinite(entry.second) ||
            !std::isfinite(cell_demand[entry.first]))
            return false;
        double after = cell_demand[entry.first] + entry.second;
        const double tolerance = 1.0e-9 * std::max(
            1.0, std::max(fabs(cell_demand[entry.first]),
                          fabs(entry.second)));
        if (after < 0.0 && after >= -tolerance) after = 0.0;
        if (!std::isfinite(after) || after < 0.0) return false;
        updates.push_back({entry.first, after});
    }
    for (const auto& update : updates)
        cell_demand[update.first] = update.second;
    return true;
}

// Candidate generation needs a local marginal signal, not a repeated global
// detailed-routability proof.  CUGR-style resource costs are evaluated only on
// the cells touched by the replacement; the complete die/layer image is still
// rebuilt at round checkpoints by evaluate_physical_access_snapshot_cpu().
// Physical Pattern uses this signal as a continuous soft price or telemetry,
// avoiding an entire routing-layer scan for every L/Z/3-bend candidate.
static inline f3dgr::PhysicalAccessTypedDelta
evaluate_physical_access_marginal_delta_cpu(
    const vector<pair<int, double>>& wire_deltas,
    const vector<pair<int, double>>& via_deltas,
    const vector<float>& wire_demand,
    const vector<float>& wire_capacity,
    const vector<float>& via_demand,
    const vector<double>& fixed_pin_pressure) {
    map<int, double> cell_deltas;
    if (!append_physical_access_wire_cell_deltas_cpu(
            wire_deltas, cell_deltas) ||
        !append_physical_access_via_cell_deltas_cpu(
            via_deltas, cell_deltas))
        return {};

    f3dgr::PhysicalAccessTypedDelta result;
    result.valid = true;
    if (cell_deltas.empty()) return result;

    struct BucketPair {
        f3dgr::PhysicalAccessBucketMetric before;
        f3dgr::PhysicalAccessBucketMetric after;
    };
    map<pair<int, int>, BucketPair> buckets;
    auto add_cell = [](double demand_value,
                       double capacity_value,
                       f3dgr::PhysicalAccessBucketMetric& metric) {
        const bool positive_capacity = capacity_value > 0.001;
        const double excess = positive_capacity
            ? max(0.0, demand_value - capacity_value)
            : (demand_value > 0.001 ? demand_value : 0.0);
        const double utilization = positive_capacity
            ? demand_value / capacity_value
            : (excess > 0.0 ? 1.0e12 : 0.0);
        metric.worst_utilization = max(
            metric.worst_utilization, utilization);
        metric.total_excess += excess;
        metric.convex_energy += positive_capacity
            ? demand_value * demand_value / capacity_value
            : excess * excess;
        metric.overfull_cells += excess > 0.0;
    };

    for (const auto& entry : cell_deltas) {
        if (fabs(entry.second) <= 1.0e-12) continue;
        double before = 0.0;
        double capacity_value = 0.0;
        if (!physical_access_cell_state_cpu(
                entry.first, wire_demand, wire_capacity, via_demand,
                fixed_pin_pressure, before, capacity_value))
            return {};
        double after = before + entry.second;
        const double tolerance =
            1.0e-6 * max(1.0, max(fabs(before), fabs(entry.second)));
        if (!std::isfinite(after) || after < -tolerance) return {};
        if (after < 0.0) after = 0.0;

        const GridCoord cell = IDX_decode(entry.first);
        const int die = stage3_layer_die_cpu(cell.l);
        if (die < 0) return {};
        BucketPair& bucket = buckets[{die, cell.l}];
        add_cell(before, capacity_value, bucket.before);
        add_cell(after, capacity_value, bucket.after);

        const bool before_over = capacity_value > 0.001
            ? before > capacity_value + 0.001 : before > 0.001;
        const bool after_over = capacity_value > 0.001
            ? after > capacity_value + 0.001 : after > 0.001;
        result.new_overfull_cells += !before_over && after_over;
        result.relieved_overfull_cells += before_over && !after_over;
        ++result.touched_cells;
    }

    for (const auto& entry : buckets) {
        const BucketPair& bucket = entry.second;
        if (!f3dgr::validPhysicalAccessBucketMetric(bucket.before) ||
            !f3dgr::validPhysicalAccessBucketMetric(bucket.after))
            return {};
        const int comparison = f3dgr::comparePhysicalAccessBucketMetric(
            bucket.after, bucket.before);
        result.regressed_buckets += comparison > 0;
        result.improved_buckets += comparison < 0;
        result.before.worst_utilization = max(
            result.before.worst_utilization,
            bucket.before.worst_utilization);
        result.before.overfull_cells += bucket.before.overfull_cells;
        result.before.total_excess += bucket.before.total_excess;
        result.before.convex_energy += bucket.before.convex_energy;
        result.after.worst_utilization = max(
            result.after.worst_utilization,
            bucket.after.worst_utilization);
        result.after.overfull_cells += bucket.after.overfull_cells;
        result.after.total_excess += bucket.after.total_excess;
        result.after.convex_energy += bucket.after.convex_energy;
        ++result.touched_buckets;
    }
    result.valid = f3dgr::validPhysicalAccessBucketMetric(result.before) &&
        f3dgr::validPhysicalAccessBucketMetric(result.after);
    return result;
}

static inline PhysicalAccessSnapshotCpu
evaluate_physical_access_snapshot_cpu(
    const vector<float>& wire_demand,
    const vector<float>& wire_capacity,
    const vector<float>& via_demand,
    const vector<double>& fixed_pin_pressure) {
    PhysicalAccessSnapshotCpu result;
    if (wire_demand.size() != static_cast<size_t>(TOTAL_GRID_SIZE) ||
        wire_capacity.size() != static_cast<size_t>(TOTAL_GRID_SIZE) ||
        via_demand.size() != static_cast<size_t>(TOTAL_GRID_SIZE) ||
        fixed_pin_pressure.size() != static_cast<size_t>(TOTAL_GRID_SIZE))
        return result;
    for (int cell_index = 0; cell_index < TOTAL_GRID_SIZE; ++cell_index) {
        const GridCoord cell = IDX_decode(cell_index);
        if (!IDX_in_bounds(cell.l, cell.x, cell.y)) return {};
        const int die = stage3_layer_die_cpu(cell.l);
        if (die < 0) return {};
        double cell_demand = 0.0;
        double cell_capacity = 0.0;
        if (!physical_access_cell_state_cpu(
                cell_index, wire_demand, wire_capacity, via_demand,
                fixed_pin_pressure, cell_demand, cell_capacity))
            return {};
        auto& metric = result.by_die_layer[{die, cell.l}];
        const bool positive_capacity = cell_capacity > 0.001;
        const double excess = positive_capacity
            ? max(0.0, cell_demand - cell_capacity)
            : (cell_demand > 0.001 ? cell_demand : 0.0);
        const double utilization = positive_capacity
            ? cell_demand / cell_capacity
            : (excess > 0.0 ? 1.0e12 : 0.0);
        metric.worst_utilization = max(
            metric.worst_utilization, utilization);
        metric.total_excess += excess;
        metric.convex_energy += positive_capacity
            ? cell_demand * cell_demand / cell_capacity
            : excess * excess;
        metric.overfull_cells += excess > 0.0;
    }
    for (const auto& entry : result.by_die_layer) {
        if (!f3dgr::validPhysicalAccessBucketMetric(entry.second))
            return {};
        result.aggregate.worst_utilization = max(
            result.aggregate.worst_utilization,
            entry.second.worst_utilization);
        result.aggregate.total_excess += entry.second.total_excess;
        result.aggregate.convex_energy += entry.second.convex_energy;
        result.aggregate.overfull_cells += entry.second.overfull_cells;
    }
    result.valid = f3dgr::validPhysicalAccessBucketMetric(result.aggregate);
    return result;
}

}  // namespace graph
#endif  // F3DGR_DATABASE_PART_3

#if defined(F3DGR_DATABASE_PART_4)
// ---- moved source boundary: database/graph_3d_routing.hpp ----



#include <algorithm>
#include <cstddef>
#include <limits>
#include <vector>

namespace f3dgr {

struct GuideBox {
    int x_lo = 0;
    int y_lo = 0;
    int x_hi = 0;
    int y_hi = 0;
    int layer = -1;
};

inline bool operator==(const GuideBox& lhs, const GuideBox& rhs) {
    return lhs.x_lo == rhs.x_lo && lhs.y_lo == rhs.y_lo &&
           lhs.x_hi == rhs.x_hi && lhs.y_hi == rhs.y_hi &&
           lhs.layer == rhs.layer;
}

inline GuideBox normalizedGuideBox(GuideBox box) {
    if (box.x_lo > box.x_hi) std::swap(box.x_lo, box.x_hi);
    if (box.y_lo > box.y_hi) std::swap(box.y_lo, box.y_hi);
    return box;
}

inline bool guideIntervalsTouchOrOverlap(int first_hi, int second_lo) {
    return second_lo <= first_hi ||
           (first_hi != std::numeric_limits<int>::max() &&
            second_lo == first_hi + 1);
}

// Merge only when the union is still one rectangle.  This removes duplicate
// and collinear guide fragments without filling an L-shaped gap with new guide
// area.  Coordinates are GCell indices, so consecutive intervals differ by 1.
inline std::vector<GuideBox> coalesceGuideBoxes(
    const std::vector<GuideBox>& input) {
    std::vector<GuideBox> boxes;
    boxes.reserve(input.size());
    for (GuideBox box : input) {
        box = normalizedGuideBox(box);
        if (box.layer >= 0) boxes.push_back(box);
    }

    auto canonical_less = [](const GuideBox& lhs, const GuideBox& rhs) {
        if (lhs.layer != rhs.layer) return lhs.layer < rhs.layer;
        if (lhs.y_lo != rhs.y_lo) return lhs.y_lo < rhs.y_lo;
        if (lhs.y_hi != rhs.y_hi) return lhs.y_hi < rhs.y_hi;
        if (lhs.x_lo != rhs.x_lo) return lhs.x_lo < rhs.x_lo;
        return lhs.x_hi < rhs.x_hi;
    };
    std::sort(boxes.begin(), boxes.end(), canonical_less);
    boxes.erase(std::unique(boxes.begin(), boxes.end()), boxes.end());

    bool changed = true;
    while (changed) {
        changed = false;

        // Horizontal pass: identical layer/y span, touching x intervals.
        std::sort(boxes.begin(), boxes.end(), canonical_less);
        std::vector<GuideBox> horizontal;
        horizontal.reserve(boxes.size());
        for (const GuideBox& box : boxes) {
            if (!horizontal.empty()) {
                GuideBox& back = horizontal.back();
                if (back.layer == box.layer && back.y_lo == box.y_lo &&
                    back.y_hi == box.y_hi &&
                    guideIntervalsTouchOrOverlap(back.x_hi, box.x_lo)) {
                    const int old_hi = back.x_hi;
                    back.x_hi = std::max(back.x_hi, box.x_hi);
                    changed = changed || old_hi != back.x_hi || box == back;
                    continue;
                }
            }
            horizontal.push_back(box);
        }
        boxes.swap(horizontal);

        // Vertical pass: identical layer/x span, touching y intervals.
        std::sort(boxes.begin(), boxes.end(),
                  [](const GuideBox& lhs, const GuideBox& rhs) {
                      if (lhs.layer != rhs.layer)
                          return lhs.layer < rhs.layer;
                      if (lhs.x_lo != rhs.x_lo) return lhs.x_lo < rhs.x_lo;
                      if (lhs.x_hi != rhs.x_hi) return lhs.x_hi < rhs.x_hi;
                      if (lhs.y_lo != rhs.y_lo) return lhs.y_lo < rhs.y_lo;
                      return lhs.y_hi < rhs.y_hi;
                  });
        std::vector<GuideBox> vertical;
        vertical.reserve(boxes.size());
        for (const GuideBox& box : boxes) {
            if (!vertical.empty()) {
                GuideBox& back = vertical.back();
                if (back.layer == box.layer && back.x_lo == box.x_lo &&
                    back.x_hi == box.x_hi &&
                    guideIntervalsTouchOrOverlap(back.y_hi, box.y_lo)) {
                    const int old_hi = back.y_hi;
                    back.y_hi = std::max(back.y_hi, box.y_hi);
                    changed = changed || old_hi != back.y_hi || box == back;
                    continue;
                }
            }
            vertical.push_back(box);
        }
        boxes.swap(vertical);
    }

    std::sort(boxes.begin(), boxes.end(), canonical_less);
    return boxes;
}

}  // namespace f3dgr
#endif  // F3DGR_DATABASE_PART_4


#if defined(F3DGR_DATABASE_ROUTING_DATABASE_INITIALIZATION_PART)
// ---- moved source boundary: database/routing_database_initialization.hpp ----
// The initializer expands inside the historical `routedb` namespace call-site,
// so allocation order and global-state lifetime stay unchanged.
// Reuse the same adjacent-track proxy after pin reservations are released.
// This refresh changes capacity only; physical via demand stays authoritative.
static inline std::pair<int, double>
refresh_ordinary_via_capacity_from_tracks_cpu() {
    if (!three_d_enabled || three_d_via_edge_capacity == nullptr)
        return {0, 0.0};
    std::fill(three_d_via_edge_capacity,
              three_d_via_edge_capacity + TOTAL_GRID_SIZE, 0.0f);
    auto gcell_track_capacity = [] (int l, int x, int y) {
        if (l < 0 || l >= L || !IDX_in_bounds(l, x, y)) return 0.0;
        const auto& layer_cap = db::capacity[l + 1];
        const int direction = (l & 1) ^ DIR;
        double sum = 0.0;
        int count = 0;
        auto add = [&] (int ax, int ay) {
            if (ax < 0 || ay < 0 || ax >= layer_X[l] || ay >= layer_Y[l] ||
                (direction == 0 ? ax + 1 >= layer_X[l] : ay + 1 >= layer_Y[l]))
                return;
            const double value = max(0.0, layer_cap[ax][ay]);
            if (value <= 0.001) return;
            sum += value;
            ++count;
        };
        add(x, y);
        if (direction == 0) add(x - 1, y);
        else add(x, y - 1);
        return count > 0 ? sum / count : 0.0;
    };
    int sites = 0;
    double total = 0.0;
    for (int l = 0; l + 1 < L; ++l) {
        if (isDieCrossingAdjacent(l, l + 1) || !isLegalTransition(l, l + 1))
            continue;
        const int lx = min(layer_X[l], layer_X[l + 1]);
        const int ly = min(layer_Y[l], layer_Y[l + 1]);
        for (int x = 0; x < lx; ++x)
            for (int y = 0; y < ly; ++y) {
                const double proxy = min(gcell_track_capacity(l, x, y),
                                         gcell_track_capacity(l + 1, x, y));
                if (proxy <= 0.001) continue;
                const double value = max(1.0, proxy);
                three_d_via_edge_capacity[IDX(l, x, y)] = static_cast<float>(value);
                ++sites;
                total += value;
            }
    }
    return {sites, total};
}

void build_routing_database() {


    const int MAX_LEN_INT = 1700000000, MAX_LEN_DOUBLE = 1700000000;
    static int *temp_int = new int[MAX_LEN_INT];
    static double *temp_double = new double[MAX_LEN_DOUBLE];
    static float *temp_float = new float[MAX_LEN_DOUBLE];

    // internal route grid uses one fewer metal layer dimension than cap `db::L` (see contract doc).
    L = db::L - 1;
    X = db::X;
    Y = db::Y;
    XY = max(X, Y);

    // Initialize per-layer grid arrays (heterogeneous grid support).
    // Default is homogeneous cap X/Y; a .3d.json may supply per-die or per-layer dimensions.
    hostMallocManaged(&layer_X, L * sizeof(int));
    hostMallocManaged(&layer_Y, L * sizeof(int));
    hostMallocManaged(&layer_XY, L * sizeof(int));
    hostMallocManaged(&layer_offset, (L + 1) * sizeof(int));
    MAX_X = 0;
    MAX_Y = 0;
    hetero_grid = false;
    for (int l = 0; l < L; l++) {
        const int l_db = l + 1;
        int lx = X;
        int ly = Y;
        const auto& cfg = threed::g_three_d_config;
        if (cfg.enabled && cfg.has_grid_config) {
            if (l_db < 0 || l_db >= (int)cfg.layer_grid_x.size() ||
                l_db >= (int)cfg.layer_grid_y.size()) {
                throw runtime_error("heterogeneous grid config missing routing layer dimensions");
            }
            lx = cfg.layer_grid_x[l_db];
            ly = cfg.layer_grid_y[l_db];
            if (lx <= 0 || ly <= 0) throw runtime_error("heterogeneous grid dimensions must be positive");
            if (lx > X || ly > Y) {
                throw runtime_error("heterogeneous grid dimensions larger than cap grid are not supported yet");
            }
        }
        layer_X[l] = lx;
        layer_Y[l] = ly;
        layer_XY[l] = lx * ly;
        MAX_X = max(MAX_X, lx);
        MAX_Y = max(MAX_Y, ly);
        hetero_grid = hetero_grid || lx != X || ly != Y;
    }
    layer_offset[0] = 0;
    for (int l = 0; l < L; l++) {
        layer_offset[l + 1] = layer_offset[l] + layer_XY[l];
    }
    TOTAL_GRID_SIZE = layer_offset[L];
    if (LOG && hetero_grid) {
        cerr << "[hetero-grid] per-layer routing grid:";
        for (int l = 0; l < L; ++l) cerr << " l" << l << "=" << layer_X[l] << "x" << layer_Y[l];
        cerr << " total=" << TOTAL_GRID_SIZE << "\n";
    }

    worst_wns = db::worst_wns;
    worst_tns = db::worst_tns;
    worst_wns_std = db::worst_wns_std;
    worst_tns_std = db::worst_tns_std;
    max_grid_len = db::max_grid_len;
    GLOBAL_PARAM_CUDB1 = GLOBAL_PARAM1;
    GLOBAL_PARAM_CUDB2 = GLOBAL_PARAM2;
    // Timing data remains available for reporting and net ordering.  The
    // legacy per-via timing term is intentionally disabled until its scale is
    // calibrated against post-DRT STA; enabling it with the default parameter
    // changes topology without a demonstrated TNS/WNS benefit.
    VIA_TIMING_COST = 0.0f;
    //ROUTE_PER_PIN = 3 * int(GLOBAL_PARAM2 + 0.5f);
    // Mainline 3.x emits denser 3D tree edges; raise per-pin route buffer to avoid overflow.
    ROUTE_PER_PIN = 2048;
    route_segment_append_fail_count = 0;
    three_d_enabled = threed::g_three_d_config.enabled;
    if (three_d_hbt_edge_legal != nullptr) hostFree(three_d_hbt_edge_legal);
    if (three_d_hbt_edge_capacity != nullptr) hostFree(three_d_hbt_edge_capacity);
    if (three_d_hbt_edge_demand != nullptr) hostFree(three_d_hbt_edge_demand);
    if (three_d_hbt_edge_reserved != nullptr) hostFree(three_d_hbt_edge_reserved);
    if (three_d_hbt_edge_cost != nullptr) hostFree(three_d_hbt_edge_cost);
    if (three_d_via_edge_capacity != nullptr) hostFree(three_d_via_edge_capacity);
    if (three_d_via_edge_demand != nullptr) hostFree(three_d_via_edge_demand);
    if (three_d_hbt_edge_upper_x != nullptr) hostFree(three_d_hbt_edge_upper_x);
    if (three_d_hbt_edge_upper_y != nullptr) hostFree(three_d_hbt_edge_upper_y);
    if (three_d_net_paired_hbt_start != nullptr) hostFree(three_d_net_paired_hbt_start);
    if (three_d_net_paired_hbt_count != nullptr) hostFree(three_d_net_paired_hbt_count);
    if (three_d_paired_hbt_lower_l != nullptr) hostFree(three_d_paired_hbt_lower_l);
    if (three_d_paired_hbt_lower_x != nullptr) hostFree(three_d_paired_hbt_lower_x);
	    if (three_d_paired_hbt_lower_y != nullptr) hostFree(three_d_paired_hbt_lower_y);
	    if (three_d_paired_hbt_upper_x != nullptr) hostFree(three_d_paired_hbt_upper_x);
	    if (three_d_paired_hbt_upper_y != nullptr) hostFree(three_d_paired_hbt_upper_y);
	    if (three_d_hbt_site_net_start != nullptr) hostFree(three_d_hbt_site_net_start);
	    if (three_d_hbt_site_net_count != nullptr) hostFree(three_d_hbt_site_net_count);
	    if (three_d_hbt_site_occupying_net != nullptr) hostFree(three_d_hbt_site_occupying_net);
    three_d_hbt_edge_legal = nullptr;
    three_d_hbt_edge_capacity = nullptr;
    three_d_hbt_edge_demand = nullptr;
    three_d_hbt_edge_reserved = nullptr;
    three_d_hbt_edge_cost = nullptr;
    three_d_via_edge_capacity = nullptr;
    three_d_via_edge_demand = nullptr;
    three_d_hbt_edge_upper_x = nullptr;
    three_d_hbt_edge_upper_y = nullptr;
    three_d_paired_hbt_assignment_enabled = false;
    three_d_backend_hbt_reselection_active = false;
    three_d_hbt_reservations_active = false;
    three_d_hbt_resource_phase =
        (int)f3dgr::HbtResourcePhase::Planning;
    three_d_paired_hbt_assignment_total = 0;
    three_d_net_paired_hbt_start = nullptr;
    three_d_net_paired_hbt_count = nullptr;
    three_d_paired_hbt_lower_l = nullptr;
    three_d_paired_hbt_lower_x = nullptr;
	    three_d_paired_hbt_lower_y = nullptr;
	    three_d_paired_hbt_upper_x = nullptr;
	    three_d_paired_hbt_upper_y = nullptr;
	    three_d_hbt_site_net_start = nullptr;
	    three_d_hbt_site_net_count = nullptr;
	    three_d_hbt_site_occupying_net = nullptr;
	    three_d_hbt_edge_legal_count = 0;
	    three_d_hbt_site_assignment_total = 0;
    three_d_hbt_offset_edge_count = 0;
    three_d_hbt_edge_capacity_total = 0.0;
    three_d_hbt_edge_reserved_total = 0.0;
    three_d_hbt_candidate_net_count = 0;
    three_d_hbt_candidate_selected_count = 0;
    three_d_decomp_net_count = 0;
    three_d_decomp_multi_die_net_count = 0;
    three_d_decomp_single_die_escape_net_count = 0;
    three_d_decomp_single_die_lifted_edge_count = 0;
    three_d_decomp_die_local_tree_count = 0;
    three_d_decomp_hbt_bridge_plan_count = 0;
    ch_rsmt_topology_candidate_count = 0;
    ch_rsmt_ca_selected_net_count = 0;
    three_d_abstract_die_demand.clear();
    three_d_abstract_die_capacity.clear();
    congestion_aware_rsmt_demand_snapshot.clear();
    congestion_aware_rsmt_capacity_snapshot.clear();
    congestion_aware_rsmt_h_demand_snapshot.clear();
    congestion_aware_rsmt_v_demand_snapshot.clear();
    congestion_aware_rsmt_h_capacity_snapshot.clear();
    congestion_aware_rsmt_v_capacity_snapshot.clear();
    congestion_aware_rsmt_layer_h_demand_snapshot.clear();
    congestion_aware_rsmt_layer_v_demand_snapshot.clear();
    congestion_aware_rsmt_h_demand_prefix.clear();
    congestion_aware_rsmt_v_demand_prefix.clear();
    congestion_aware_rsmt_h_capacity_prefix.clear();
    congestion_aware_rsmt_v_capacity_prefix.clear();
    congestion_aware_rsmt_h_overflow_prefix.clear();
    congestion_aware_rsmt_v_overflow_prefix.clear();
    congestion_aware_rsmt_h_target_pressure_prefix.clear();
    congestion_aware_rsmt_v_target_pressure_prefix.clear();
    congestion_aware_rsmt_resource_prefix_ready = false;
    congestion_aware_rsmt_overflow_prefix_ready = false;
    congestion_aware_rsmt_target_pressure_prefix_ready = false;
    three_d_abstract_die_count = 0;
    three_d_abstract_gcell_y = 0;
    congestion_aware_rsmt_snapshot_die_count = 0;
    congestion_aware_rsmt_snapshot_gcell_y = 0;
    three_d_abstract_reserved_segments = 0;
    three_d_abstract_reserved_paths = 0;
    three_d_abstract_selected_l = 0;
    three_d_abstract_selected_z = 0;
    three_d_abstract_selected_3bend = 0;
    if (three_d_enabled) {
        const auto& cfg = threed::g_three_d_config;
        three_d_num_tiers = cfg.num_tiers;
#ifndef NDEBUG
        assert((int)cfg.layer_to_tier.size() == db::L);
        assert((int)cfg.is_hbt_entry_layer.size() == db::L);
        assert((int)cfg.layer_to_die.size() == db::L);
#endif
        hostMallocManaged(&three_d_layer_to_tier, L * sizeof(int));
        hostMallocManaged(&three_d_is_hbt_entry_layer, L * sizeof(bool));
        hostMallocManaged(&three_d_allowed_tier_transition, three_d_num_tiers * three_d_num_tiers * sizeof(bool));
        hostMallocManaged(&three_d_transition_penalty, three_d_num_tiers * three_d_num_tiers * sizeof(float));
        hostMallocManaged(&three_d_per_tier_wirelength, three_d_num_tiers * sizeof(double));
        for (int l = 0; l < L; l++) {
            const int l_db = l + 1;
#ifndef NDEBUG
            assert(l_db >= 0 && l_db < db::L);
#endif
            three_d_layer_to_tier[l] = cfg.layer_to_tier[l_db];
            three_d_is_hbt_entry_layer[l] = cfg.is_hbt_entry_layer[l_db];
        }
        for (int t1 = 0; t1 < three_d_num_tiers; t1++) {
            three_d_per_tier_wirelength[t1] = 0.0;
            for (int t2 = 0; t2 < three_d_num_tiers; t2++) {
                int idx = t1 * three_d_num_tiers + t2;
                three_d_allowed_tier_transition[idx] = cfg.allowed_tier_transition[t1][t2];
                three_d_transition_penalty[idx] = cfg.transition_penalty[t1][t2];
            }
        }
        hostMallocManaged(&three_d_layer_to_die, L * sizeof(int));
        for (int l = 0; l < L; l++) {
            const int l_db = l + 1;
            int v = (l_db < (int)cfg.layer_to_die.size()) ? cfg.layer_to_die[l_db] : 0;
            three_d_layer_to_die[l] = v;
        }
        if (LOG) {
            printf("    [3d-layer-contract] db_layers=%d route_layers=%d config_index=db_layer db_layer_start=1 route_layer_to_db_layer=route_l+1 routed_db_layer_range=[1,%d)\n",
                   db::L, L, db::L);
            fflush(stdout);
        }
        three_d_hbt_total = cfg.hbt_total;
        long long fixed_hbt_count = 0;
        for (const auto &resource : cfg.bonding_resources)
            fixed_hbt_count +=
                static_cast<long long>(resource.blocked_sites.size());
        // In Pin3D blocked_sites includes obstructions as well as occupied sites.
        if (f3dgr::pin3dMode())
            fixed_hbt_count = db::fixed_hbt_connectivity.connections.size();
        if (fixed_hbt_count > std::numeric_limits<int>::max() ||
            (three_d_hbt_total > 0 &&
             fixed_hbt_count > three_d_hbt_total))
            throw std::runtime_error(
                "fixed HBT count exceeds global HBT capacity");
        three_d_hbt_fixed_count = static_cast<int>(fixed_hbt_count);
        three_d_hbt_via_penalty = cfg.hbt_via_penalty;
        three_d_hbt_used_count = three_d_hbt_fixed_count;
        hostMallocManaged(&three_d_hbt_edge_legal, TOTAL_GRID_SIZE * sizeof(unsigned char));
        hostMallocManaged(&three_d_hbt_edge_capacity, TOTAL_GRID_SIZE * sizeof(float));
        hostMallocManaged(&three_d_hbt_edge_demand, TOTAL_GRID_SIZE * sizeof(float));
        hostMallocManaged(&three_d_hbt_edge_reserved, TOTAL_GRID_SIZE * sizeof(float));
        hostMallocManaged(&three_d_hbt_edge_cost, TOTAL_GRID_SIZE * sizeof(float));
        hostMallocManaged(&three_d_hbt_edge_upper_x, TOTAL_GRID_SIZE * sizeof(int));
        hostMallocManaged(&three_d_hbt_edge_upper_y, TOTAL_GRID_SIZE * sizeof(int));
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
            three_d_hbt_edge_legal[idx] = 0;
            three_d_hbt_edge_capacity[idx] = 0.0f;
            three_d_hbt_edge_demand[idx] = 0.0f;
            three_d_hbt_edge_reserved[idx] = 0.0f;
            three_d_hbt_edge_cost[idx] = 0.0f;
            three_d_hbt_edge_upper_x[idx] = -1;
            three_d_hbt_edge_upper_y[idx] = -1;
        }
        if (f3dgr::pin3dMode()) {
            // Pin3D publishes available portals after the mandatory moves.
        } else if (cfg.has_bonding_resources) {
            auto access_layer_matches = [&] (const threed::BondingResource& br, int lower_route_l) -> bool {
                int upper_route_l = lower_route_l + 1;
                int lower_access_route_l = br.lower_access_layer >= 0 ? map_db_layer_to_route_layer(br.lower_access_layer) : -1;
                int upper_access_route_l = br.upper_access_layer >= 0 ? map_db_layer_to_route_layer(br.upper_access_layer) : -1;
                if (lower_access_route_l >= 0 && upper_access_route_l >= 0) {
                    return (lower_access_route_l == lower_route_l && upper_access_route_l == upper_route_l) ||
                           (lower_access_route_l == upper_route_l && upper_access_route_l == lower_route_l);
                }
                if (lower_access_route_l >= 0)
                    return lower_access_route_l == lower_route_l || lower_access_route_l == upper_route_l;
                if (upper_access_route_l >= 0)
                    return upper_access_route_l == lower_route_l || upper_access_route_l == upper_route_l;
                return true;
            };
            for (int l = 0; l + 1 < L; ++l) {
                if (!isDieCrossingAdjacent(l, l + 1)) continue;
                if (!isAllowedTierTransition(l, l + 1)) continue;
                const int d0 = three_d_layer_to_die[l];
                const int d1 = three_d_layer_to_die[l + 1];
                const int l_db0 = l + 1;
                const int l_db1 = l + 2;
                int lx = layer_X[l];
                int ly = layer_Y[l];
                for (int x = 0; x < lx; ++x) {
                    for (int y = 0; y < ly; ++y) {
                        threed::Point p0 = cfg.physicalFromGrid(d0, l_db0, x, y);
                        auto sites = cfg.candidateBondingSitesNear(p0, -1.0, d0, d1);
                        if (sites.empty()) continue;
                        int idx = IDX(l, x, y);
                        for (const auto& site_id : sites) {
                            const auto& br = cfg.bonding_resources[site_id.resource_id];
                            if (!access_layer_matches(br, l)) continue;
                            if (br.isBlockedSite(site_id.bx, site_id.by)) continue;
                            threed::Point site = cfg.bondingSitePhysicalLocation(
                                site_id.resource_id, site_id.bx, site_id.by);
                            // A physical HBT lattice site is one resource, even
                            // when several GCells fall inside capture_radius.
                            // Only the nearest lower-die GCell may represent it.
                            threed::GridPoint lower_grid =
                                cfg.nearestGridFromPhysical(d0, l_db0, site);
                            if (lower_grid.x != x || lower_grid.y != y) continue;
                            threed::GridPoint upper_grid = cfg.nearestGridFromPhysical(d1, l_db1, site);
                            int ux = upper_grid.x;
                            int uy = upper_grid.y;
                            if (!IDX_in_bounds(l + 1, ux, uy)) continue;
                            threed::Point p1 = cfg.physicalFromGrid(d1, l_db1, ux, uy);
                            double d_upper = hypot(site.x - p1.x, site.y - p1.y);
                            if (d_upper > br.capture_radius + 1.0e-9) continue;
                            if (three_d_hbt_edge_legal[idx] &&
                                (three_d_hbt_edge_upper_x[idx] != ux ||
                                 three_d_hbt_edge_upper_y[idx] != uy))
                                continue;
                            if (!three_d_hbt_edge_legal[idx]) {
                                three_d_hbt_edge_legal[idx] = 1;
                                three_d_hbt_edge_upper_x[idx] = ux;
                                three_d_hbt_edge_upper_y[idx] = uy;
                                three_d_hbt_edge_legal_count++;
                                if (ux != x || uy != y) three_d_hbt_offset_edge_count++;
                            }
                            // Competition resource contract: one physical HBT
                            // site can be occupied by exactly one transition.
                            three_d_hbt_edge_capacity[idx] =
                                (float)threed::kHbtCapacityPerSite;
                            const float hbt_scale = static_cast<float>(
                                max(0.0, ROUTING_HBT_COST_SCALE));
                            float site_cost = hbt_scale * max(1.0f, three_d_hbt_via_penalty +
                                (float)br.delay + (float)(0.001 * br.resistance + 0.001 * br.capacitance));
                            three_d_hbt_edge_cost[idx] = three_d_hbt_edge_cost[idx] <= 0.0f
                                ? site_cost : min(three_d_hbt_edge_cost[idx], site_cost);
                        }
                    }
                }
            }
            for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
                if (!three_d_hbt_edge_legal[idx]) continue;
                three_d_hbt_edge_capacity_total += three_d_hbt_edge_capacity[idx];
            }
        } else {
            for (int l = 0; l + 1 < L; ++l) {
                if (!isDieCrossingAdjacent(l, l + 1)) continue;
                if (!isAllowedTierTransition(l, l + 1)) continue;
                int lx = min(layer_X[l], layer_X[l + 1]);
                int ly = min(layer_Y[l], layer_Y[l + 1]);
                for (int x = 0; x < lx; ++x) {
                    for (int y = 0; y < ly; ++y) {
                        int idx = IDX(l, x, y);
                        three_d_hbt_edge_legal[idx] = 1;
                        three_d_hbt_edge_upper_x[idx] = x;
                        three_d_hbt_edge_upper_y[idx] = y;
                        three_d_hbt_edge_legal_count++;
                    }
                }
            }
            const float per_edge_hbt_capacity =
                (float)threed::kHbtCapacityPerSite;
            for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
                if (!three_d_hbt_edge_legal[idx]) continue;
                three_d_hbt_edge_capacity[idx] = per_edge_hbt_capacity;
                three_d_hbt_edge_cost[idx] = static_cast<float>(
                    max(0.0, ROUTING_HBT_COST_SCALE)) *
                    max(1.0f, three_d_hbt_via_penalty);
                three_d_hbt_edge_capacity_total += per_edge_hbt_capacity;
            }
        }
        if (LOG) {
            cerr << "[3d-hbt-resource] legal_edges=" << three_d_hbt_edge_legal_count
                 << " model=" << (cfg.has_bonding_resources ? "physical_bonding" : "uniform_aligned")
                 << " offset_edges=" << three_d_hbt_offset_edge_count
                 << " addable_capacity=" << three_d_hbt_edge_capacity_total
                 << " fixed=" << three_d_hbt_fixed_count
                 << " global_capacity=" << three_d_hbt_total << "\n";
        }
    } else {
        three_d_num_tiers = 0;
        three_d_layer_to_tier = nullptr;
        three_d_is_hbt_entry_layer = nullptr;
        three_d_allowed_tier_transition = nullptr;
        three_d_transition_penalty = nullptr;
        three_d_per_tier_wirelength = nullptr;
        three_d_layer_to_die = nullptr;
        three_d_hbt_total = 0;
        three_d_hbt_fixed_count = 0;
        three_d_hbt_used_count = 0;
        three_d_hbt_via_penalty = 0.0f;
        three_d_hbt_edge_legal_count = 0;
        three_d_hbt_offset_edge_count = 0;
        three_d_hbt_edge_capacity_total = 0.0;
        three_d_hbt_edge_reserved_total = 0.0;
        three_d_hbt_candidate_net_count = 0;
        three_d_hbt_candidate_selected_count = 0;
        three_d_decomp_net_count = 0;
        three_d_decomp_multi_die_net_count = 0;
        three_d_decomp_single_die_escape_net_count = 0;
        three_d_decomp_single_die_lifted_edge_count = 0;
        three_d_decomp_die_local_tree_count = 0;
        three_d_decomp_hbt_bridge_plan_count = 0;
        ch_rsmt_topology_candidate_count = 0;
        ch_rsmt_ca_selected_net_count = 0;
        three_d_die_local_assignment_net_count = 0;
        three_d_die_local_assignment_feasible_count = 0;
        three_d_die_local_assignment_fallback_count = 0;
        three_d_die_local_assignment_components = 0;
        three_d_die_local_assignment_boundary_stitches = 0;
        three_d_die_local_problem_net_count = 0;
        three_d_die_local_problem_bottom_terminals = 0;
        three_d_die_local_problem_top_terminals = 0;
        three_d_die_local_problem_bottom_hbt_boundaries = 0;
        three_d_die_local_problem_top_hbt_boundaries = 0;
        three_d_die_local_problem_bottom_edges = 0;
        three_d_die_local_problem_top_edges = 0;
    }
    //std::cout << "Size of net class: " << sizeof(net) << " bytes" << std::endl;
    //std::cout << "Size of reserving nets: " << sizeof(net) * db::nets.size() / 1024.0 / 1024.0 / 1024.0 << " GB" << std::endl;
    nets.reserve(db::nets.size());

    if (db::fixed_hbt_connectivity.connection_ids_by_input_net.size() !=
        db::nets.size()) {
        db::fixed_hbt_connectivity = {};
        db::fixed_hbt_connectivity.connection_ids_by_input_net.resize(
            db::nets.size());
    }
    if (PRINT_INPUT_DIAGNOSTICS) {
        size_t connected_input_nets = 0;
        for (const auto &connection_ids :
             db::fixed_hbt_connectivity.connection_ids_by_input_net) {
            if (!connection_ids.empty()) connected_input_nets++;
        }
        printf("    [fixed-hbt-input] db_nets=%zu fixed_hbts=%zu connected_input_nets=%zu\n",
               db::nets.size(),
               db::fixed_hbt_connectivity.connections.size(),
               connected_input_nets);
    }


    int MAX_PIN_SIZE = 200000;
    int net_break_count = 0, max_pin_cnt = 1;
    for(int db_net_id = 0; db_net_id < db::nets.size(); db_net_id++) {
        auto &db_net = db::nets[db_net_id];
        if (db_net.isLocal()) continue;
        max_pin_cnt = max(max_pin_cnt, (int) db_net.pins.size());
        if(db_net.pins.size() <= MAX_PIN_SIZE) {

            net new_net;
            new_net.driver_pin = map_db_encoded_pin_to_route_encoded(db_net.driver_pin);
            new_net.driver_pin_db_encoded = db_net.driver_pin;
            new_net.pins = db_net.pins;
            new_net.pins_db_encoded = db_net.pins;
            if(!db_net.extra_routes.empty()) {
                unordered_set<int> seen_pin_db(
                    new_net.pins_db_encoded.begin(),
                    new_net.pins_db_encoded.end());
                for(int pin_db_encoded : db_net.extra_routes) {
                    if(pin_db_encoded < 0) continue;
                    if(!seen_pin_db.insert(pin_db_encoded).second) continue;
                    new_net.pins.push_back(pin_db_encoded);
                    new_net.pins_db_encoded.push_back(pin_db_encoded);
                }
            }
            new_net.original_net_id = db_net_id;
            new_net.input_die = db_net.input_die;
            new_net.input_is_presplit = db_net.input_is_presplit;
            new_net.layer_edge_costs = db_net.layer_edge_costs;
            for(auto &p : new_net.pins)
                p = map_db_encoded_pin_to_route_encoded(p);
            db_net.subnets.emplace_back(nets.size());
            nets.emplace_back(move(new_net));
            db_net.unfinished_subnet_count = db_net.subnets.size();
            continue;
        }
        // Split very high-pin nets into subnets; driver pin assignment is stable for current benchmarks.
        printf("net count: %zu\n", db::nets.size());
        printf("pin count: %zu for net id %d, name %s\n",
               db_net.pins.size(), db_net_id, db_net.name.c_str());
        net_break_count++;
        vector<int> pins = db_net.pins, pins_db = db_net.pins, sz(db_net.pins.size(), 1), par(db_net.pins.size());
        vector<tuple<int, int, int>> edges;
        edges.reserve(db_net.pins.size() * db_net.pins.size() / 2);

        function<int(int)> find_par = [&] (int x) { return x == par[x] ? x : par[x] = find_par(par[x]); };

        for(int i = 0; i < db_net.pins.size(); i++) {
            par[i] = i;
            pins[i] = map_db_encoded_pin_to_route_encoded(pins[i]);
            for(int j = 0; j < i; j++) {
                int x0 = db_net.pins[i] / Y % X, y0 = db_net.pins[i] % Y;
                int x1 = db_net.pins[j] / Y % X, y1 = db_net.pins[j] % Y;
                edges.emplace_back(make_tuple(j, i, abs(x0 - x1) + abs(y0 - y1)));
            }
        }
        sort(edges.begin(), edges.end(), [&] (tuple<int, int, int> l, tuple<int, int, int> r) {
            return get<2> (l) < get<2> (r);
        });
        for(auto e : edges) {
            int u = find_par(get<0> (e)), v = find_par(get<1> (e));
            if(u == v || sz[u] + sz[v] > MAX_PIN_SIZE) continue;
            if(sz[u] > sz[v]) swap(u, v);
            par[u] = v;
            sz[v] += sz[u];
        }
        vector<vector<int>> new_pins(pins.size());
        vector<vector<int>> new_pins_db(pins.size());
        for(int i = 0; i < pins.size(); i++) {
            new_pins[find_par(i)].emplace_back(pins[i]);
            new_pins_db[find_par(i)].emplace_back(pins_db[i]);
        }
        for(auto e : edges) {
            int u = get<0> (e), v = get<1> (e);
            int par_u = find_par(u), par_v = find_par(v);
            if(par_u == par_v) continue;
            if(sz[par_u] > sz[par_v]) {
                swap(u, v);
                swap(par_u, par_v);
            }
            sz[par_u]++;
            new_pins[par_u].emplace_back(pins[v]);
            new_pins_db[par_u].emplace_back(pins_db[v]);
            par[par_v] = par_u;
            db_net.subnets.emplace_back(nets.size());
            nets.emplace_back(net());
            nets.back().pins = move(new_pins[par_v]);
            nets.back().pins_db_encoded = move(new_pins_db[par_v]);
            nets.back().driver_pin = map_db_encoded_pin_to_route_encoded(db_net.driver_pin);
            nets.back().driver_pin_db_encoded = db_net.driver_pin;
            nets.back().pins.push_back(nets.back().driver_pin); //WCY: force add driver pin
            nets.back().pins_db_encoded.push_back(db_net.driver_pin);
            nets.back().original_net_id = db_net_id;
            nets.back().input_die = db_net.input_die;
            nets.back().input_is_presplit = db_net.input_is_presplit;
            nets.back().layer_edge_costs = db_net.layer_edge_costs;
        }
        for(int i = 0; i < pins.size(); i++) if(find_par(i) == i) {
            db_net.subnets.emplace_back(nets.size());
            nets.emplace_back(net());
            nets.back().pins = move(new_pins[i]);
            nets.back().pins_db_encoded = move(new_pins_db[i]);
            nets.back().driver_pin = map_db_encoded_pin_to_route_encoded(db_net.driver_pin);
            nets.back().driver_pin_db_encoded = db_net.driver_pin;
            nets.back().pins.push_back(nets.back().driver_pin); //WCY: force add driver pin
            nets.back().pins_db_encoded.push_back(db_net.driver_pin);
            nets.back().original_net_id = db_net_id;
            nets.back().input_die = db_net.input_die;
            nets.back().input_is_presplit = db_net.input_is_presplit;
            nets.back().layer_edge_costs = db_net.layer_edge_costs;
        }
        db_net.unfinished_subnet_count = db_net.subnets.size();
    }
    pin_cnt_sum_cpu.resize(1 + nets.size(), 0);
    for(int i = 0; i < nets.size(); i++) {
        nets[i].calc_hpwl();
        pin_cnt_sum_cpu[i + 1] = pin_cnt_sum_cpu[i] + nets[i].pins.size();
    }
    if(PRINT_INPUT_DIAGNOSTICS) {
        printf("    MAX PINS: %d\n", max_pin_cnt);
        printf("    Broken Nets: %d\n", net_break_count);
    }


    NET_NUM = nets.size();


    DIR = db::layers[1].dir;
    unit_length_wire_cost = db::unit_length_wire_cost;
    unit_via_cost = db::unit_via_cost;

    assert(X - 1 <= MAX_LEN_INT);
    for(int i = 0; i < X - 1; i++) temp_int[i] = db::x_edge_len[i];
    hostMalloc(&x_edge_len, (X - 1) * sizeof(int));
    hostCopy(x_edge_len, temp_int, (X - 1) * sizeof(int), HOST_COPY_HOST_TO_RUNTIME);

    assert(X <= MAX_LEN_INT);
    for(int i = 0; i < X; i++) temp_int[i] = db::x_grid_len[i];
    hostMalloc(&x_grid_len, X * sizeof(int));
    hostCopy(x_grid_len, temp_int, X * sizeof(int), HOST_COPY_HOST_TO_RUNTIME);


    assert(Y - 1 <= MAX_LEN_INT);
    for(int i = 0; i < Y - 1; i++) temp_int[i] = db::y_edge_len[i];
    hostMalloc(&y_edge_len, (Y - 1) * sizeof(int));
    hostCopy(y_edge_len, temp_int, (Y - 1) * sizeof(int), HOST_COPY_HOST_TO_RUNTIME);

    assert(Y <= MAX_LEN_INT);
    for(int i = 0; i < Y; i++) temp_int[i] = db::y_grid_len[i];
    hostMalloc(&y_grid_len, Y * sizeof(int));
    hostCopy(y_grid_len, temp_int, Y * sizeof(int), HOST_COPY_HOST_TO_RUNTIME);

    assert(L <= MAX_LEN_DOUBLE);
    for(int i = 0; i < L; i++) temp_double[i] = db::unit_length_short_costs[i + 1];
    hostMalloc(&unit_length_short_costs, L * sizeof(double));
    hostCopy(unit_length_short_costs, temp_double, L * sizeof(double), HOST_COPY_HOST_TO_RUNTIME);

    assert(TOTAL_GRID_SIZE <= MAX_LEN_DOUBLE);
#ifndef NDEBUG
    // Sanity: IDX(l,x,y) uses route_l in [0, L); flat ids decode through per-layer offsets.
    layer_index::assert_route_layer_for_idx(0, L, "build_routing_database IDX l=0");
    if (L > 0 && layer_X[L - 1] > 0 && layer_Y[L - 1] > 0) {
        GridCoord max_gc = IDX_decode(IDX(L - 1, layer_X[L - 1] - 1, layer_Y[L - 1] - 1));
        assert(max_gc.l == L - 1);
        assert(max_gc.x == layer_X[L - 1] - 1);
        assert(max_gc.y == layer_Y[L - 1] - 1);
        layer_index::assert_route_layer_for_idx(L - 1, L, "build_routing_database IDX l=L-1");
    }
#endif
    for(int idx = 0; idx < TOTAL_GRID_SIZE; idx++) temp_float[idx] = 0.0f;
    for(int l = 0; l < L; l++)
        for(int x = 0; x < layer_X[l]; x++)
            for(int y = 0; y < layer_Y[l]; y++)
                temp_float[IDX(l, x, y)] = db::capacity[l + 1][x][y];
    hostMalloc(&capacity, TOTAL_GRID_SIZE * sizeof(float));
    hostCopy(capacity, temp_float, TOTAL_GRID_SIZE * sizeof(float), HOST_COPY_HOST_TO_RUNTIME);
    if (three_d_enabled) {
        hostMallocManaged(&three_d_via_edge_capacity,
                          TOTAL_GRID_SIZE * sizeof(float));
        hostMallocManaged(&three_d_via_edge_demand,
                          TOTAL_GRID_SIZE * sizeof(float));
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx) {
            three_d_via_edge_capacity[idx] = 0.0f;
            three_d_via_edge_demand[idx] = 0.0f;
        }
        const auto [ordinary_via_sites, ordinary_via_capacity_total] =
            refresh_ordinary_via_capacity_from_tracks_cpu();
        if (LOG) {
            printf("    [ordinary-via-resource] layer_pair_sites=%d soft_capacity=%.6g model=adjacent-gcell-track-proxy\n",
                   ordinary_via_sites, ordinary_via_capacity_total);
            fflush(stdout);
        }
    }
    hostMalloc(&pin_acc_num, (1 + NET_NUM) * sizeof(int));
    hostCopy(pin_acc_num, pin_cnt_sum_cpu.data(), (1 + NET_NUM) * sizeof(int), HOST_COPY_HOST_TO_RUNTIME);
    PIN_NUM = pin_cnt_sum_cpu.back();

    if(LOG && PRINT_INPUT_DIAGNOSTICS) cerr << "PIN_NUM " << PIN_NUM << endl;


    assert(PIN_NUM <= MAX_LEN_INT);

    for(auto &dbnet : db::nets)
        for(auto pin : dbnet.pins)
            if(pin < X * Y) total_via_count++;

    for(int i = 0, pin_id = 0; i < NET_NUM; i++)
        for(auto pin : nets[i].pins) {
#ifndef NDEBUG
            // Packed subnet pins: same encoding as routedb::net::pins (cap-scale z < db::L after netlist).
            assert(pin >= 0);
            GridCoord pgc = IDX_decode(pin);
            assert(IDX_in_bounds(pgc.l, pgc.x, pgc.y));
#endif
            temp_int[pin_id++] = pin;
        }
    hostMalloc(&pins, PIN_NUM * sizeof(int));
    hostCopy(pins, temp_int, PIN_NUM * sizeof(int), HOST_COPY_HOST_TO_RUNTIME);


    net_x_cpu.resize(NET_NUM);
    net_y_cpu.resize(NET_NUM);


    all_track_cnt = 0;
    for(int l = 0; l < L; l++) all_track_cnt += (l & 1 ^ DIR) ? layer_X[l] : layer_Y[l];
    assert(all_track_cnt <= MAX_LEN_INT);
    for(int l = 0, cnt = 0; l < L; l++) {
        if((l & 1 ^ DIR) == 0) for(int y = 0; y < layer_Y[l]; y++) temp_int[cnt++] = l * XY + y;
        if((l & 1 ^ DIR) == 1) for(int x = 0; x < layer_X[l]; x++) temp_int[cnt++] = l * XY + x;
        if(l + 1 == L) assert(cnt == all_track_cnt);
    }
    hostMalloc(&idx2track, all_track_cnt * sizeof(int));
    hostCopy(idx2track, temp_int, sizeof(int) * all_track_cnt, HOST_COPY_HOST_TO_RUNTIME);

    hostMalloc(&tcost, TOTAL_GRID_SIZE * sizeof(float));
    if (TIMING_ENABLED) {
        //WCY: init tcost
        assert(TOTAL_GRID_SIZE <= MAX_LEN_DOUBLE);
        for(int idx = 0; idx < TOTAL_GRID_SIZE; idx++) temp_float[idx] = 0.0f;
        for(int l = 0; l < L; l++)
            for(int x = 0; x < layer_X[l]; x++)
                for(int y = 0; y < layer_Y[l]; y++)
                    temp_float[IDX(l, x, y)] = db::resistance[l][x][y] * db::capacitance[l][x][y] / db::unit_len_r / db::unit_len_c;
        hostCopy(tcost, temp_float, TOTAL_GRID_SIZE * sizeof(float), HOST_COPY_HOST_TO_RUNTIME);
    } else {
        hostMemset(tcost, 0, TOTAL_GRID_SIZE * sizeof(float));
    }

    //WCY: init net_wns, net_tns
    net_wns_cpu.resize(NET_NUM);
    net_tns_cpu.resize(NET_NUM);
    if (TIMING_ENABLED) {
        for(int i = 0; i < NET_NUM; i++) {
            net_wns_cpu[i] = db::nets[nets[i].original_net_id].std_wns;
            assert(db::nets[nets[i].original_net_id].pins.size() > 1);
            //net_tns is actually tns per path in origin net
            net_tns_cpu[i] = db::nets[nets[i].original_net_id].std_tns;
        }
    } else {
        std::fill(net_wns_cpu.begin(), net_wns_cpu.end(), 0.0);
        std::fill(net_tns_cpu.begin(), net_tns_cpu.end(), 0.0);
    }

    //WCY: init net_hpwl
    net_hpwl_cpu.resize(NET_NUM);
    for(int i = 0; i < NET_NUM; i++) {
        net_hpwl_cpu[i] = nets[i].hpwl;
        assert(nets[i].hpwl > 0);
    }
    hostMalloc(&net_wns, NET_NUM * sizeof(double));
    hostMalloc(&net_tns, NET_NUM * sizeof(double));
    if (TIMING_ENABLED) {
        hostCopy(net_wns, net_wns_cpu.data(), NET_NUM * sizeof(double), HOST_COPY_HOST_TO_RUNTIME);
        hostCopy(net_tns, net_tns_cpu.data(), NET_NUM * sizeof(double), HOST_COPY_HOST_TO_RUNTIME);
    } else {
        hostMemset(net_wns, 0, NET_NUM * sizeof(double));
        hostMemset(net_tns, 0, NET_NUM * sizeof(double));
    }
    hostMalloc(&net_hpwl, NET_NUM * sizeof(short));
    hostCopy(net_hpwl, net_hpwl_cpu.data(), NET_NUM * sizeof(short), HOST_COPY_HOST_TO_RUNTIME);



    hostMallocManaged(&routes, (ROUTE_PER_PIN * PIN_NUM) * sizeof(int));
    hostMallocManaged(&routes_demand, (ROUTE_PER_PIN * PIN_NUM) * sizeof(unsigned char));
    // The first grouped STA refresh can read a subnet before the
    // physical writer has visited it. Slot zero is the next write
    // index. One is a valid, empty route even on a reused allocation.
    for (int i=0; i<NET_NUM; ++i)
        routes[std::size_t(pin_cnt_sum_cpu[i])*ROUTE_PER_PIN] = 1;

    hostMalloc(&wcost, TOTAL_GRID_SIZE * sizeof(float));
    hostMalloc(&vcost, TOTAL_GRID_SIZE * sizeof(float));
    hostMalloc(&history_cost, TOTAL_GRID_SIZE * sizeof(float));
    hostMalloc(&presum, TOTAL_GRID_SIZE * sizeof(double));
    hostMalloc(&tcost_presum, TOTAL_GRID_SIZE * sizeof(double)); //WCY: presum for *tcost
    if (!TIMING_ENABLED)
        hostMemset(tcost_presum, 0, TOTAL_GRID_SIZE * sizeof(double));
    hostMalloc(&demand, TOTAL_GRID_SIZE * sizeof(float));
    hostMalloc(&pre_demand, TOTAL_GRID_SIZE * sizeof(int));



    hostMalloc(&net_ids, NET_NUM * sizeof(int));
    hostMalloc(&last, TOTAL_GRID_SIZE * sizeof(int));
    hostMalloc(&timestamp, TOTAL_GRID_SIZE * sizeof(int));




    hostMemset(demand, 0, sizeof(float) * TOTAL_GRID_SIZE);
    hostMemset(history_cost, 0, sizeof(float) * TOTAL_GRID_SIZE);
    hostMemset(timestamp, 0, sizeof(int) * TOTAL_GRID_SIZE);
    hostMemset(pre_demand, 0, sizeof(int) * TOTAL_GRID_SIZE);

    net_ids_cpu = new int[NET_NUM];
}
#endif  // F3DGR_DATABASE_ROUTING_DATABASE_INITIALIZATION_PART

// Route-slot journal storage and runtime retain their original dependency positions.
#if defined(F3DGR_DATABASE_ROUTE_JOURNAL_CONTRACT_PART)
#ifndef F3DGR_DATABASE_ROUTE_JOURNAL_CONTRACT_EMITTED
#define F3DGR_DATABASE_ROUTE_JOURNAL_CONTRACT_EMITTED
namespace graph {

// Route transaction storage is a value handoff. Runtime capture, restore, and
// reset timing remain owned by the graph transaction implementation.
struct RouteTransactionBackupCpu {
    std::vector<int> net_ids;
    std::vector<std::size_t> offsets;
    std::vector<std::size_t> sizes;
    std::vector<int> route_data;
    std::vector<unsigned char> route_demand_data;
    std::vector<unsigned char> backed_net;

    void reset();
};

}  // namespace graph

#endif  // F3DGR_DATABASE_ROUTE_JOURNAL_CONTRACT_EMITTED
#endif  // F3DGR_DATABASE_ROUTE_JOURNAL_CONTRACT_PART

#if defined(F3DGR_DATABASE_ROUTE_JOURNAL_RUNTIME_PART)
#ifndef F3DGR_DATABASE_ROUTE_JOURNAL_RUNTIME_EMITTED
#define F3DGR_DATABASE_ROUTE_JOURNAL_RUNTIME_EMITTED
namespace graph {

inline void RouteTransactionBackupCpu::reset() {
    net_ids.clear();
    offsets.clear();
    sizes.clear();
    route_data.clear();
    route_demand_data.clear();
    backed_net.assign(max(0, NET_NUM), 0);
}

static inline void backup_route_transaction_net_cpu(
    RouteTransactionBackupCpu &backup,
    int net_id) {
    if (net_id < 0 || net_id >= NET_NUM || ROUTE_PER_PIN <= 0) return;
    if ((int)backup.backed_net.size() != NET_NUM)
        backup.backed_net.assign(max(0, NET_NUM), 0);
    if (backup.backed_net[net_id]) return;

    int pin_begin = pin_cnt_sum_cpu[net_id];
    int pin_end = pin_cnt_sum_cpu[net_id + 1];
    int pin_cnt = max(0, pin_end - pin_begin);
    size_t slot_count = (size_t)pin_cnt * (size_t)ROUTE_PER_PIN;
    size_t base = (size_t)pin_begin * (size_t)ROUTE_PER_PIN;
    size_t offset = backup.route_data.size();

    backup.net_ids.push_back(net_id);
    backup.offsets.push_back(offset);
    backup.sizes.push_back(slot_count);
    backup.route_data.insert(backup.route_data.end(),
                             routes + base, routes + base + slot_count);
    backup.route_demand_data.insert(backup.route_demand_data.end(),
                                    routes_demand + base,
                                    routes_demand + base + slot_count);
    backup.backed_net[net_id] = 1;
}

static inline void restore_route_state_cpu(
    const vector<int> &route_backup,
    const vector<unsigned char> &route_demand_backup) {
    size_t route_slots = (size_t)PIN_NUM * (size_t)ROUTE_PER_PIN;
    if (route_backup.size() == route_slots)
        std::copy(route_backup.begin(), route_backup.end(), routes);
    if (route_demand_backup.size() == route_slots)
        std::copy(route_demand_backup.begin(), route_demand_backup.end(), routes_demand);
    if (three_d_enabled && three_d_layer_to_die != nullptr)
        rebuild_authoritative_demand_from_current_routes();
    else
        rebuild_all_demand_from_routes();
}

static inline void restore_route_transaction_state_cpu(
    const RouteTransactionBackupCpu &backup) {
    bool restored_any = false;
    for (size_t i = 0; i < backup.net_ids.size(); ++i) {
        int net_id = backup.net_ids[i];
        if (net_id < 0 || net_id >= NET_NUM) continue;
        int pin_begin = pin_cnt_sum_cpu[net_id];
        size_t base = (size_t)pin_begin * (size_t)ROUTE_PER_PIN;
        size_t offset = backup.offsets[i];
        size_t slot_count = backup.sizes[i];
        if (offset + slot_count > backup.route_data.size() ||
            offset + slot_count > backup.route_demand_data.size())
            continue;
        std::copy(backup.route_data.begin() + offset,
                  backup.route_data.begin() + offset + slot_count,
                  routes + base);
        std::copy(backup.route_demand_data.begin() + offset,
                  backup.route_demand_data.begin() + offset + slot_count,
                  routes_demand + base);
        canonical_route_graph_mark_dirty_net_cpu(net_id);
        if (net_id >= 0 && net_id < (int)nets.size())
            mark_three_d_route_state_dirty_db_net_cpu(
                nets[net_id].original_net_id);
        restored_any = true;
    }
    if (restored_any)
        mark_three_d_route_slots_mutated_cpu("stage3_route_rollback");
    if (three_d_enabled && three_d_layer_to_die != nullptr)
        rebuild_authoritative_demand_from_current_routes();
    else
        rebuild_all_demand_from_routes();
}

}  // namespace graph

#endif  // F3DGR_DATABASE_ROUTE_JOURNAL_RUNTIME_EMITTED
#endif  // F3DGR_DATABASE_ROUTE_JOURNAL_RUNTIME_PART

#if defined(F3DGR_DATABASE_ROUTE_JOURNAL_OVERLAY_PART)
#ifndef F3DGR_DATABASE_ROUTE_JOURNAL_OVERLAY_EMITTED
#define F3DGR_DATABASE_ROUTE_JOURNAL_OVERLAY_EMITTED
namespace graph {
namespace physical_overflow_trunk_detail {

inline bool appendRouteBackupImage(
    RouteTransactionBackupCpu& destination,
    const RouteTransactionBackupCpu& source,
    std::size_t ordinal) {
    if (ordinal >= source.net_ids.size() ||
        ordinal >= source.offsets.size() || ordinal >= source.sizes.size())
        return false;
    const int net_id = source.net_ids[ordinal];
    if (net_id < 0 || net_id >= NET_NUM) return false;
    if (destination.backed_net.size() !=
        static_cast<std::size_t>(std::max(0, NET_NUM)))
        destination.backed_net.assign(std::max(0, NET_NUM), 0);
    if (destination.backed_net[net_id] != 0) return true;
    const std::size_t offset = source.offsets[ordinal];
    const std::size_t size = source.sizes[ordinal];
    if (offset > source.route_data.size() ||
        size > source.route_data.size() - offset ||
        offset > source.route_demand_data.size() ||
        size > source.route_demand_data.size() - offset)
        return false;
    const std::size_t destination_offset = destination.route_data.size();
    destination.net_ids.push_back(net_id);
    destination.offsets.push_back(destination_offset);
    destination.sizes.push_back(size);
    destination.route_data.insert(
        destination.route_data.end(),
        source.route_data.begin() + offset,
        source.route_data.begin() + offset + size);
    destination.route_demand_data.insert(
        destination.route_demand_data.end(),
        source.route_demand_data.begin() + offset,
        source.route_demand_data.begin() + offset + size);
    destination.backed_net[net_id] = 1;
    return true;
}

inline bool appendRouteBackupImages(
    RouteTransactionBackupCpu& destination,
    const RouteTransactionBackupCpu& source) {
    const std::size_t count = source.net_ids.size();
    if (source.offsets.size() != count || source.sizes.size() != count)
        return false;
    for (std::size_t ordinal = 0; ordinal < count; ++ordinal) {
        if (!appendRouteBackupImage(destination, source, ordinal))
            return false;
    }
    return true;
}

inline bool routeBackupImageMatchesCurrent(
    const RouteTransactionBackupCpu& backup,
    std::size_t ordinal) {
    if (ordinal >= backup.net_ids.size() ||
        ordinal >= backup.offsets.size() ||
        ordinal >= backup.sizes.size())
        return false;
    const int net_id = backup.net_ids[ordinal];
    if (net_id < 0 || net_id >= NET_NUM) return false;
    const std::size_t base =
        static_cast<std::size_t>(pin_cnt_sum_cpu[net_id]) *
        static_cast<std::size_t>(ROUTE_PER_PIN);
    const std::size_t offset = backup.offsets[ordinal];
    const std::size_t size = backup.sizes[ordinal];
    if (offset > backup.route_data.size() ||
        size > backup.route_data.size() - offset ||
        offset > backup.route_demand_data.size() ||
        size > backup.route_demand_data.size() - offset)
        return false;
    for (std::size_t slot = 0; slot < size; ++slot) {
        if (routes[base + slot] != backup.route_data[offset + slot] ||
            routes_demand[base + slot] !=
                backup.route_demand_data[offset + slot])
            return false;
    }
    return true;
}

inline bool restoredEntryBestOverlayMatchesCurrent(
    const RouteTransactionBackupCpu& entry,
    const RouteTransactionBackupCpu& best) {
    const auto coverage = f3dgr::negotiated_routing::
        evaluateEntryBestOverlayCoverage(entry.net_ids, best.net_ids);
    if (!coverage.valid) return false;
    for (std::size_t ordinal = 0; ordinal < best.net_ids.size(); ++ordinal) {
        if (!routeBackupImageMatchesCurrent(best, ordinal)) return false;
    }
    for (std::size_t ordinal = 0; ordinal < entry.net_ids.size(); ++ordinal) {
        const int net_id = entry.net_ids[ordinal];
        const bool overlaid = net_id >= 0 &&
            net_id < static_cast<int>(best.backed_net.size()) &&
            best.backed_net[net_id] != 0;
        if (!overlaid && !routeBackupImageMatchesCurrent(entry, ordinal))
            return false;
    }
    return true;
}

inline bool captureCurrentRouteImages(
    const std::set<int>& net_ids,
    RouteTransactionBackupCpu& output) {
    output.reset();
    for (int net_id : net_ids) {
        backup_route_transaction_net_cpu(output, net_id);
        if (net_id < 0 || net_id >= NET_NUM ||
            net_id >= static_cast<int>(output.backed_net.size()) ||
            output.backed_net[net_id] == 0)
            return false;
    }
    return output.net_ids.size() == net_ids.size();
}

}  // namespace physical_overflow_trunk_detail
}  // namespace graph

#endif  // F3DGR_DATABASE_ROUTE_JOURNAL_OVERLAY_EMITTED
#endif  // F3DGR_DATABASE_ROUTE_JOURNAL_OVERLAY_PART

#if defined(F3DGR_DATABASE_INPUT_DATABASE_PART)
// Input database values, ownership and file readers.
namespace db {

struct layer {
    string name;
    int dir;//0: horizontal/X; 1: vertical/Y
    double min_len;
    double via_landing_length_below = 0.0;
    double via_landing_length_above = 0.0;
    double rpersq, cpersqdist;  // r and c info
    double width;  // Default width (um)
};

struct net {

    // init with pin name and slack info. Fit the ispd2025 format.
    void init_with_name_slack(int num, vector<vector<int>> &p, vector<string> &n, vector<double> &s, int minx, int maxx, int miny, int maxy, const vector<int> *preferred_access = nullptr);
    int hpwl, unfinished_subnet_count;
    string name;
    // True when the input design has already split this net at an HBT
    // boundary.  The embedded OpenROAD adapter supplies this explicitly.
    bool input_is_presplit = false;
    int input_die = -1;
    // Stable terminal identities are required by the OpenROAD handoff.  The
    // routing core may merge coincident access points, so names must stay
    // aligned with pin_access_groups rather than with the deduplicated pins.
    vector<string> pin_names;
    //vector<vector<int>> access_points;
    vector<int> pins, validation_pins, extra_routes, subnets;
    // A local net can still own physical access vias and timing terminals.
    // Unclassified extra routes (e.g. HBT endpoints) stay with the router.
    bool local_via_stack = false;
    bool isLocal() const {
        return pins.size() == 1 && (extra_routes.empty() || local_via_stack);
    }
    vector<vector<int>> pin_access_groups;
    // FastRoute layer-specific wire usage cost, indexed by db routing layer
    // (metal1 == 0).  Ordinary same-layer GRT overflow must use these weights
    // to match OpenROAD's updateEdge2DAnd3DUsage()/Final congestion report.
    vector<unsigned char> layer_edge_costs;
    // Both vectors are aligned 1:1 with pin_access_groups.  preferred stores
    // the routing anchor imported from OpenROAD; committed stores the one AP
    // actually covered by the final route.  Candidate APs are alternatives,
    // not zero-cost connections to each other.
    vector<int> preferred_pin_access, committed_pin_access;
    // WNS and TNS
    double wns, tns;
    std::unordered_map<int, double> loc_to_slack;
    float std_wns, std_tns;
    int driver_pin;
};

const int MAX_NET_NUM = 60000000;

int L, X, Y;
int lef_unit(-1), def_unit(-1);
double unit_length_wire_cost, unit_via_cost;
vector<double> unit_length_short_costs;
double wns_weight, tns_weight, power_weight, overflow_weight;
vector<int> x_edge_len, y_edge_len, dr_x, dr_y, dr2gr_x, dr2gr_y, x_grid_len, y_grid_len, x_grid_center, y_grid_center;
vector<layer> layers;
vector<vector<vector<double>>> capacity;
// Capacity without the pin-access reservation; empty unless it is restored
// before Maze.
vector<vector<vector<double>>> capacity_before_reserve;
vector<vector<vector<double>>> resistance;
vector<vector<vector<double>>> capacitance;
vector<net> nets;
// Immutable bridge metadata for HBT instances already present in the input.
// db::nets remains a one-to-one image of the testcase nets; this index never
// merges their terminals or changes their RSMT ownership.
f3dgr::input::FixedHbtConnectivityIndex fixed_hbt_connectivity;
std::unordered_map<std::string, int> def_instance_die;
double worst_wns(0.0), worst_wns_std(0.0); //WCY: Worst WNS for all the nets
double worst_tns(0.0), worst_tns_std(0.0); //WCY: Worst TNS per path for all the nets
int max_grid_len(0); //WCY: Max grid length for all the x and y grids. In def unit.
double unit_len_r(0.0), unit_len_c(0.0); //WCY: unit length (def and net file unit) r and c in Metal 1 layer.

// Database-owned timing normalization is declared before input readers use it.
float parallelMeanWns(const std::vector<net>& nets);
float parallelStdDevWns(const std::vector<net>& nets, float mean);
float parallelStdDevTns(const std::vector<net>& nets, float mean = 0.0);
void parallelStandardize(std::vector<net>& nets);

//WCY: init with pin name and slack info. Fit the ispd2025 format.
void read(
    const char cap_file_name[],
    const char net_file_name[],
    const char def_file_name[],
    const char lef_file_name[],
    std::string cong_file_name,
    const std::string &three_d_config_file_name = "") {
    double input_start_time = elapsed_time();
    threed::ThreeDConfig input_three_d_cfg;
    std::vector<int> first_layer_for_die;
    long long def_tier_rewritten_access_points = 0;
    long long def_tier_upper_access_points = 0;
    long long def_tier_bottom_access_points = 0;

    auto has_suffix = [] (const std::string &s, const std::string &suffix) {
        return s.size() >= suffix.size() &&
               s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
    };
    auto normalize_def_name = [] (std::string s) {
        auto replace_all = [] (std::string &text, const std::string &from,
                               const std::string &to) {
            size_t pos = 0;
            while((pos = text.find(from, pos)) != std::string::npos) {
                text.replace(pos, from.size(), to);
                pos += to.size();
            }
        };
        if(!s.empty() && s[0] == '\\') s.erase(s.begin());
        replace_all(s, "\\[", "[");
        replace_all(s, "\\]", "]");
        return s;
    };
    auto die_from_tier_suffix = [&] (const std::string &name) {
        if(has_suffix(name, "_upper")) return 1;
        if(has_suffix(name, "_bottom") || has_suffix(name, "_lower")) return 0;
        return -1;
    };
    auto die_from_partition_id_line = [&] (const std::string &line) {
        size_t pos = line.find("partition_id");
        if(pos == std::string::npos) pos = line.find("PARTITION_ID");
        if(pos == std::string::npos) return -1;
        for(size_t i = pos; i < line.size(); i++) {
            if(line[i] == '0') return 1; // TaiWei convention: partition_id 0 => upper.
            if(line[i] == '1') return 0; // TaiWei convention: partition_id 1 => bottom.
        }
        return -1;
    };
    auto instance_from_pin_name = [] (const std::string &pin_name) {
        size_t slash = pin_name.rfind('/');
        if(slash == std::string::npos) return std::string();
        return pin_name.substr(0, slash);
    };
    auto rebuild_first_layer_for_die = [&] () {
        int max_die = -1;
        if(!input_three_d_cfg.layer_to_die.empty()) {
            for(int die : input_three_d_cfg.layer_to_die)
                max_die = std::max(max_die, die);
        }
        first_layer_for_die.assign(std::max(2, max_die + 1), -1);
        if(!input_three_d_cfg.layer_to_die.empty()) {
            for(int l = 0; l < (int)input_three_d_cfg.layer_to_die.size() && l < L; l++) {
                int die = input_three_d_cfg.layer_to_die[l];
                if(die >= 0) {
                    if(die >= (int)first_layer_for_die.size())
                        first_layer_for_die.resize(die + 1, -1);
                    if(first_layer_for_die[die] < 0)
                        first_layer_for_die[die] = l;
                }
            }
        }
        if(L > 0) {
            if(first_layer_for_die[0] < 0) first_layer_for_die[0] = 0;
            if(first_layer_for_die.size() < 2) first_layer_for_die.resize(2, -1);
            if(first_layer_for_die[1] < 0) first_layer_for_die[1] = std::min(std::max(0, L / 2), L - 1);
        }
    };
    auto apply_def_tier_to_access_layer = [&] (const std::string &pin_name, int original_l) {
        std::string inst = instance_from_pin_name(pin_name);
        if(inst.empty()) return original_l;
        auto it = def_instance_die.find(normalize_def_name(inst));
        if(it == def_instance_die.end()) return original_l;
        int die = it->second;
        if(die < 0 || die >= (int)first_layer_for_die.size()) return original_l;
        if(die == 1) def_tier_upper_access_points++;
        else if(die == 0) def_tier_bottom_access_points++;
        int original_die = -1;
        if(original_l >= 0 && original_l < (int)input_three_d_cfg.layer_to_die.size())
            original_die = input_three_d_cfg.layer_to_die[original_l];
        if(original_die == die) return original_l;
        int mapped_l = first_layer_for_die[die];
        if(!layer_index::is_valid_cap_layer(mapped_l, L)) return original_l;
        if(mapped_l != original_l) def_tier_rewritten_access_points++;
        return mapped_l;
    };

    auto read_int = [&] (vector<char> &buffer, size_t &buf_pt) {
        int ans = 0;
        while(!isdigit(buffer[buf_pt])) buf_pt++;
        for(; isdigit(buffer[buf_pt]); buf_pt++) ans = ans * 10 + buffer[buf_pt] - '0';
        return ans;
    };
    auto read_double = [&] (vector<char> &buffer, size_t &buf_pt) {
        double ans = 0, scale = 0;
        while(!isdigit(buffer[buf_pt])) buf_pt++;
        bool neg = false;
        if(buffer[buf_pt - 1] == '-') neg = true;
        for(; isdigit(buffer[buf_pt]) || buffer[buf_pt] == '.'; buf_pt++)
            if(buffer[buf_pt] == '.')
                scale = 1;
            else
                scale *= 10, ans = ans * 10 + buffer[buf_pt] - '0';
        ans = (scale == 0) ? ans : ans / scale;
        ans = (neg) ? -ans : ans;
        return ans;
    };
    auto read_string = [&] (vector<char> &buffer, size_t &buf_pt, string &str) {
        while(buffer[buf_pt] == ' ' || buffer[buf_pt] == '\n') buf_pt++;
        size_t beg = buf_pt;
        while(buffer[buf_pt] != ' ' && buffer[buf_pt] != '\n') buf_pt++;
        str.resize(buf_pt - beg);
        for(size_t i = 0; i < str.size(); i++) str[i] = buffer[beg + i];
    };
    //WCY: read pin name, end with ","
    auto read_pin_name = [&] (vector<char> &buffer, size_t &buf_pt, string &str) {

        while(buffer[buf_pt] == ' ' || buffer[buf_pt] == '\n' || buffer[buf_pt] == '(' ) buf_pt++;
        size_t beg = buf_pt;
        while(buffer[buf_pt] != ',') buf_pt++;
        str.resize(buf_pt - beg);
        for(size_t i = 0; i < str.size(); i++) str[i] = buffer[beg + i];
    };
    //WCY: read slack, slack may be nagetive
    auto read_slack = [&] (vector<char> &buffer, size_t &buf_pt) {
        double ans = 0;
        int scale_e = 0;
        bool neg = false;
        while(!isdigit(buffer[buf_pt])) buf_pt++;
        if(buffer[buf_pt - 1] == '-') neg = true;
        for(; isdigit(buffer[buf_pt]) || buffer[buf_pt] == '.'; buf_pt++)
            if(buffer[buf_pt] == '.')
                scale_e = 0;
            else
                scale_e--, ans = ans * 10 + buffer[buf_pt] - '0';
        ans = neg ? -ans : ans;
        int e = 0;
        if(buffer[buf_pt] == 'e'){
            e = (buffer[buf_pt + 1] == '-') ? -read_int(buffer, buf_pt) : read_int(buffer, buf_pt);
        }
        ans = ans * std::pow(10, scale_e + e);
        return ans;
    };



    //WCY: read lef file
    auto read_lef = [&] (const char lef_file_name[]) {
        double lef_start_time = elapsed_time();
        std::ifstream lef_file(string(lef_file_name), std::ios::ate);
        if(!lef_file.good()) cout << "failed to open the lef file" << endl;
        size_t fsize = lef_file.tellg();
        lef_file.seekg(0, std::ios::beg);
        std::vector<char> buffer;
        buffer.resize(fsize + 1);
        if (!lef_file.read(buffer.data(), fsize)) {
            std::cerr << "Error: Could not read the file fully" << std::endl;
            exit(1);
        }
        buffer[fsize] = 0;

        int target_layer;
        std::string line;
        std::string temp;
        std::string current_layer;
        std::string tmp_width;
        std::istringstream buffer_stream(std::string(buffer.begin(), buffer.end()));
        std::vector<std::string> layer_names(layers.size());
        for(int i = 0; i < layers.size(); i++) layer_names[i] = layers[i].name;
        std::vector<bool> layer_seen(layers.size(), false);
        target_layer = layer_names.size();

        //Parses the GCELLGRID section and calculate gcell grid length and center.
        while (std::getline(buffer_stream, line)) {
            if ((lef_unit == -1) && (line.substr(0, 5) == "UNITS")) {  // Check if the line starts with "UNITS"
                std::getline(buffer_stream, line);  // Get the next line
                std::istringstream line_stream(line);
                // Read the tokens in the line
                line_stream >> temp;  // First token should be "DATABASE", we ignore it
                line_stream >> temp;  // Second token should be "MICRONS", we ignore it
                line_stream >> temp;  // Third token should be the number we want
                lef_unit = std::stoi(temp);
            }
            // Check for "LAYER xxx"
            if (line.find("LAYER ") == 0) {
                // Extract the layer name
                std::istringstream line_stream(line);
                line_stream >> temp; // Skip "LAYER "
                line_stream >> current_layer;
                target_layer = std::find(layer_names.begin(), layer_names.end(), current_layer) - layer_names.begin();
                if(target_layer < layer_names.size()) layer_seen[target_layer] = true;
            }
            // If we are in a target layer, extract properties
            if (target_layer < layer_names.size()) {
                std::istringstream line_stream(line);
                line_stream >> temp;
                if (temp == "RESISTANCE") {
                    line_stream >> temp; // Skip "RPERSQ"
                    line_stream >> temp; // The number we want
                    layers[target_layer].rpersq = std::stod(temp);
                }
                if (temp == "CAPACITANCE") {
                    line_stream >> temp; // Skip "CPERSQDIST"
                    line_stream >> temp; // The number we want
                    layers[target_layer].cpersqdist = std::stod(temp);
                }
                if (temp == "WIDTH") {
                    line_stream >> tmp_width;
                    line_stream >> temp;
                    // Only line like "WIDTH xxxx ;" gives the defalut
                    // avoid WIDTH in SPACINGTABLE
                    if(temp == ";")
                        layers[target_layer].width = std::stod(tmp_width);
                }
            }
            // Check for "END xxx" to leave the current layer
            if (line.find("END ") == 0) {
                // Extract the layer name
                std::istringstream line_stream(line);
                line_stream >> temp; // Skip "END "
                line_stream >> temp;
                if(temp == current_layer) target_layer = layer_names.size();
            }
        }

        int parsed_layer_count = 0;
        for(int i = 0; i < layer_seen.size(); i++)
            if(layer_seen[i]) parsed_layer_count = i + 1;
        if(parsed_layer_count > 0 && parsed_layer_count < layers.size()) {
            for(int l = parsed_layer_count; l < layers.size(); l++) {
                const int src = l % parsed_layer_count;
                layers[l].rpersq = layers[src].rpersq;
                layers[l].cpersqdist = layers[src].cpersqdist;
                layers[l].width = layers[src].width;
            }
        }
        for(int l = 0; l < layers.size(); l++) {
            if(layers[l].width <= 0.0 || layers[l].rpersq <= 0.0 || layers[l].cpersqdist <= 0.0) {
                throw std::runtime_error("missing LEF RC/width information for " + layers[l].name);
            }
        }

        // Build resistance and capacitance map
        resistance = vector<vector<vector<double>>> (L, vector<vector<double>> (X, vector<double> (Y)));
        capacitance = vector<vector<vector<double>>> (L, vector<vector<double>> (X, vector<double> (Y)));
        for(int l = 0; l < L; l++){
            for(int x = 0; x < X; x++){
                for(int y = 0; y < Y; y++){
                    // WCY: unit may be uncorrect.
                    // resistance: ohms
                    resistance[l][x][y] = layers[l].dir * layers[l].rpersq * y_grid_len[y] / def_unit / layers[l].width +
                                          (1 - layers[l].dir) * layers[l].rpersq * x_grid_len[x] / def_unit / layers[l].width;
                    // capacitance: picofarads
                    capacitance[l][x][y] = layers[l].dir * layers[l].cpersqdist * layers[l].width * y_grid_len[y] / def_unit +
                                           (1 - layers[l].dir) * layers[l].cpersqdist * layers[l].width * x_grid_len[x] / def_unit;
                }
            }
        }

        unit_len_r = layers[0].rpersq * 1 / def_unit / layers[0].width; //WCY: unit length resistance in Metal 1
        unit_len_c = layers[0].cpersqdist * layers[0].width / def_unit; //WCY: unit length capacitance in Metal 1
        //std::cout << "unit_len_r: " << db::unit_len_r << std::endl;
        //std::cout << "unit_len_c: " << db::unit_len_c << std::endl;

        printf("[%5.1f] read lef file done: duration=%.2fs", elapsed_time(), elapsed_time() - lef_start_time);
        cout << endl;
    };

    //WCY: read def file
    auto read_def = [&] (const char def_file_name[]) {
        double def_start_time = elapsed_time();
        def_instance_die.clear();
        long long def_upper_instances = 0;
        long long def_bottom_instances = 0;
        long long def_unknown_instances = 0;
        std::ifstream def_file{string(def_file_name)};
        if(!def_file.good()) {
            cout << "failed to open the def file" << endl;
        } else {
            bool in_components = false;
            std::string active_inst;
            int active_die = -1;
            auto store_active_component = [&] () {
                if(active_inst.empty()) return;
                if(active_die == 1) {
                    def_instance_die[active_inst] = active_die;
                    def_upper_instances++;
                } else if(active_die == 0) {
                    def_instance_die[active_inst] = active_die;
                    def_bottom_instances++;
                } else {
                    def_unknown_instances++;
                }
                active_inst.clear();
                active_die = -1;
            };
            std::string line;
            while(std::getline(def_file, line)) {
                if((def_unit == -1) && line.rfind("UNITS", 0) == 0) {
                    std::istringstream line_stream(line);
                    std::string temp;
                    line_stream >> temp; // UNITS
                    line_stream >> temp; // DISTANCE
                    line_stream >> temp; // MICRONS
                    line_stream >> temp;
                    if(!temp.empty()) def_unit = std::stoi(temp);
                }
                std::string trimmed = line;
                trimmed.erase(trimmed.begin(), std::find_if(trimmed.begin(), trimmed.end(), [] (unsigned char ch) {
                    return !std::isspace(ch);
                }));
                if(!in_components && trimmed.rfind("COMPONENTS", 0) == 0) {
                    in_components = true;
                    continue;
                }
                if(in_components && trimmed.rfind("END COMPONENTS", 0) == 0) {
                    store_active_component();
                    in_components = false;
                    continue;
                }
                if(!in_components) continue;

                std::istringstream component_stream(line);
                std::string dash, inst, master;
                component_stream >> dash >> inst >> master;
                if(dash == "-" && !inst.empty() && !master.empty()) {
                    store_active_component();
                    active_inst = normalize_def_name(inst);
                    active_die = die_from_partition_id_line(line);
                    if(active_die < 0) active_die = die_from_tier_suffix(master);
                    if(active_die < 0) active_die = die_from_tier_suffix(active_inst);
                } else if(!active_inst.empty()) {
                    int prop_die = die_from_partition_id_line(line);
                    if(prop_die >= 0) active_die = prop_die;
                }
                if(line.find(';') != std::string::npos)
                    store_active_component();
            }
            store_active_component();
        }

        // The contest flow does not use the ISPD-2025 fixed 4200-DBU grid.
        // Keep the geometry exported in the .cap file so guide rectangles line
        // up with the OpenROAD GCell grid.
        x_grid_len.resize(X);
        y_grid_len.resize(Y);
        for(int i = 0; i < X; ++i) {
            int src = min(i, max(0, (int)x_edge_len.size() - 1));
            x_grid_len[i] = x_edge_len.empty() ? 1 : x_edge_len[src];
        }
        for(int i = 0; i < Y; ++i) {
            int src = min(i, max(0, (int)y_edge_len.size() - 1));
            y_grid_len[i] = y_edge_len.empty() ? 1 : y_edge_len[src];
        }
        db::max_grid_len = 1;
        for(int len : x_grid_len) db::max_grid_len = max(db::max_grid_len, len);
        for(int len : y_grid_len) db::max_grid_len = max(db::max_grid_len, len);

        x_grid_center.resize(X);
        y_grid_center.resize(Y);
        int current_grid_start = 0;
        for(int i = 0; i < X; i++){
            x_grid_center[i] = current_grid_start + x_grid_len[i] / 2;
            current_grid_start += x_grid_len[i];
        }
        current_grid_start = 0;
        for(int i = 0; i < Y; i++){
            y_grid_center[i] = current_grid_start + y_grid_len[i] / 2;
            current_grid_start += y_grid_len[i];
        }
        if(def_unit <= 0) def_unit = 2000;
        printf("[%5.1f] read def file done: duration=%.2fs tier_instances=(upper=%lld,bottom=%lld,unknown=%lld)",
               elapsed_time(), elapsed_time() - def_start_time,
               def_upper_instances, def_bottom_instances, def_unknown_instances);
        cout << endl;
    };


    auto read_cap = [&] (const char cap_file_name[]) {
        double cap_start_time = elapsed_time();
        std::ifstream cap_file(string(cap_file_name), std::ios::ate);
        if(!cap_file.good()) cout << "failed to open the cap file" << endl;
        size_t fsize = cap_file.tellg();
        cap_file.seekg(0, std::ios::beg);
        std::vector<char> buffer(fsize + 1);
        cap_file.read(buffer.data(), fsize);
        buffer[fsize] = 0;
        size_t buf_pt = 0;

        L = read_int(buffer, buf_pt);
        X = read_int(buffer, buf_pt);
        Y = read_int(buffer, buf_pt);
        layers.assign(L, layer{});
        unit_length_wire_cost = read_double(buffer, buf_pt);
        unit_via_cost = read_double(buffer, buf_pt);
        unit_length_short_costs.resize(L);
        capacity = vector<vector<vector<double>>> (L, vector<vector<double>> (X, vector<double> (Y)));
        for(int i = 0; i < L; i++) unit_length_short_costs[i] = read_double(buffer, buf_pt);
        // WCY: read weight for ispd2025
        wns_weight = read_double(buffer, buf_pt);
        tns_weight = read_double(buffer, buf_pt);
        power_weight = read_double(buffer, buf_pt);
        overflow_weight = read_double(buffer, buf_pt);

        x_edge_len.resize(X - 1);
        y_edge_len.resize(Y - 1);


        for(int i = 0; i < X - 1; i++) x_edge_len[i] = read_int(buffer, buf_pt);
        for(int i = 0; i < Y - 1; i++) y_edge_len[i] = read_int(buffer, buf_pt);
        dr_x = vector<int> (X, 0);
        dr_y = vector<int> (Y, 0);
        for(int i = 0; i < X - 1; i++) dr_x[i + 1] = x_edge_len[i] + dr_x[i];
        for(int i = 0; i < Y - 1; i++) dr_y[i + 1] = y_edge_len[i] + dr_y[i];
        dr2gr_x = vector<int> (dr_x.back() + 1, -1);
        dr2gr_y = vector<int> (dr_y.back() + 1, -1);
        for(int i = 0; i < X; i++) dr2gr_x[dr_x[i]] = i;
        for(int i = 0; i < Y; i++) dr2gr_y[dr_y[i]] = i;
        for(int l = 0; l < L; l++) {
            string name;
            read_string(buffer, buf_pt, name);
            layers[l].name = name;
            layers[l].dir = read_int(buffer, buf_pt);
            layers[l].min_len = read_double(buffer, buf_pt);
            fflush(stdout);
            for(int y = 0; y < Y; y++)
                for(int x = 0; x < X; x++)
                    capacity[l][x][y] = read_double(buffer, buf_pt);
            if(l) assert(layers[l].dir != layers[l - 1].dir);
        }

        printf("[%5.1f] read cap file done: duration=%.2fs", elapsed_time(), elapsed_time() - cap_start_time);
        cout << endl;
    };


    //WCY: read net file in ispd 2025 contest format
    auto read_net_with_slack = [&] (const char net_file_name[]) {
        double net_start_time = elapsed_time();
        std::ifstream net_file(string(net_file_name), std::ios::ate);
        if(!net_file.good()) throw std::invalid_argument("failed to open the file '"s + cap_file_name + '\'');
        size_t fsize = net_file.tellg();
        net_file.seekg(0, std::ios::beg);
        std::vector<char> buffer(fsize + 1);
        net_file.read(buffer.data(), fsize);
        buffer[fsize] = 0;
        size_t buf_pt = 0;

        //std::cout << "Size of net class: " << sizeof(net) << " bytes" << std::endl;
        //std::cout << "Size of reserving nets: " << sizeof(net) * RESERVE_NETS_COUNT / 1024.0 / 1024.0 / 1024.0 << " GB" << std::endl;

        nets.reserve(RESERVE_NETS_COUNT);

        vector<vector<int>> access_points(10000, vector<int> (20));
        vector<string> pin_name(10000);
        vector<double> pin_slack(10000);
        vector<long long> ap_layer_count(L, 0);
        long long ap_total_count = 0;

        while(1) {//reading a net
            nets.emplace_back(net());
            read_string(buffer, buf_pt, nets.back().name);
            int minx = X, maxx = 0, miny = Y, maxy = 0, pin_id = 0;
            while(1) {//reading a pin (which may have multiple access points)
                if(pin_id >= 10000){
                    access_points.emplace_back(vector<int> (20));
                    pin_name.emplace_back("");
                    pin_slack.emplace_back(0.0);
                }
                access_points[pin_id][0] = 0;
                read_pin_name(buffer, buf_pt, pin_name[pin_id]);
                pin_slack[pin_id] = read_slack(buffer, buf_pt);

                while(1) {//reading an access point
                    int l = read_int(buffer, buf_pt);
                    int x = read_int(buffer, buf_pt);
                    int y = read_int(buffer, buf_pt);
                    minx = min(minx, x);
                    maxx = max(maxx, x);
                    miny = min(miny, y);
                    maxy = max(maxy, y);

                    assert(layer_index::is_valid_cap_layer(l, L));
                    l = apply_def_tier_to_access_layer(pin_name[pin_id], l);
                    assert(layer_index::is_valid_cap_layer(l, L));
                    assert(x >= 0 && x < X && y >= 0 && y < Y);
                    ap_layer_count[l]++;
                    ap_total_count++;
                    int ap = l * X * Y + x * Y + y;
                    layer_index::assert_valid_encoded(ap, X, Y, L, "db::read_net_with_slack pin (l_db cap)");
                    access_points[pin_id][++access_points[pin_id][0]] = ap;
                    assert(access_points[pin_id][0] < 20);
                    bool pin_end = false;
                    while(!isdigit(buffer[buf_pt]))
                        if(buffer[buf_pt++] == ']') { pin_end = true; break; }
                    if(pin_end) {
                        pin_id++;
                        break;
                    }
                }
                while(buffer[buf_pt] != '\n') buf_pt++;
                buf_pt++;
                if(buffer[buf_pt] == ')') {
                    nets.back().init_with_name_slack(pin_id, access_points, pin_name, pin_slack, minx, maxx, miny, maxy);
                    buf_pt++;
                    break;
                }
            }
            while(buffer[buf_pt] == ' ' || buffer[buf_pt] == '\n') buf_pt++;
            if(buf_pt == fsize) break;
        }
        db::worst_wns = min(-1e-30, db::worst_wns); //WCY: Avoid divided by 0.
        db::worst_tns = min(-1e-30, db::worst_tns); //WCY: Avoid divided by 0.

        if (TIMING_ENABLED) {
            parallelStandardize(db::nets); //WCY: standardize wns and tns.
        } else {
            // Timing is currently disabled for the 3D congestion/HBT flow. Keep
            // timing fields well-defined without paying the multi-pass standardization cost.
            db::worst_wns_std = 1.0;
            db::worst_tns_std = 1.0;
            for (auto &net : db::nets) {
                net.std_wns = 0.0f;
                net.std_tns = 0.0f;
            }
        }

        printf("[%5.1f] read net file done: duration=%.2fs", elapsed_time(), elapsed_time() - net_start_time);
        cout << endl;
        if(PRINT_INPUT_DIAGNOSTICS) {
            cout << "    [input diag] pin access points by db layer:";
            for(int l = 0; l < L; l++) cout << " l" << l << "=" << ap_layer_count[l];
            cout << " total=" << ap_total_count << endl;
        }

    };

    auto read_cong_file = [&] (std::string cong_file_name){
        double cong_start_time = elapsed_time();

        // 打开文件
        std::ifstream file(cong_file_name);
        if (!file.is_open()) {
            std::cerr << "Error: Could not open file " << cong_file_name << std::endl;
            return;
        }

        std::string line;
        while (std::getline(file, line)) {
            std::istringstream iss(line);
            int l, x, y;

            // 读取每行的三个数字
            if (!(iss >> l >> x >> y)) {
                std::cerr << "Error: Failed to parse line: " << line << std::endl;
                continue;
            }

            // 检查索引是否在有效范围内（假设 capacity 已经正确初始化）
            if (l >= 0 && l < capacity.size() &&
                x >= 0 && x < capacity[l].size() &&
                y >= 0 && y < capacity[l][x].size()) {
                capacity[l][x][y] = 0;
            } else {
                std::cerr << "Error: Invalid indices (" << l << ", " << x << ", " << y << ") in line: " << line << std::endl;
            }
        }

        file.close();

        printf("[%5.1f] read cong file done: duration=%.2fs", elapsed_time(), elapsed_time() - cong_start_time);
        cout << endl;
    };

    auto print_capacity_summary = [&] (const char *tag) {
        if(!PRINT_INPUT_DIAGNOSTICS) return;
        cout << "    [input diag] capacity summary " << tag << ":";
        cout << fixed << setprecision(0);
        for(int l = 0; l < L; l++) {
            double sum = 0.0;
            for(int y = 0; y < Y; y++)
                for(int x = 0; x < X; x++)
                    sum += capacity[l][x][y];
            cout << " l" << l << "=" << sum;
        }
        cout << defaultfloat << endl;
    };

    read_cap(cap_file_name);
    if(!three_d_config_file_name.empty()) {
        std::string ignored_msg;
        threed::loadThreeDConfigIfExists(
            three_d_config_file_name, db::L, input_three_d_cfg, ignored_msg);
    }
    rebuild_first_layer_for_die();
    read_def(def_file_name);
    read_net_with_slack(net_file_name);
    read_lef(lef_file_name);
    print_capacity_summary("raw");
    if(def_tier_rewritten_access_points > 0) {
        cout << "    [input] DEF tier map applied to pin access points: rewritten="
             << def_tier_rewritten_access_points
             << " upper_aps=" << def_tier_upper_access_points
             << " bottom_aps=" << def_tier_bottom_access_points << endl;
    }

    if(!cong_file_name.empty()) read_cong_file(cong_file_name);

    input_time = elapsed_time() - input_start_time;
}

}

#endif  // F3DGR_DATABASE_INPUT_DATABASE_PART

#if defined(F3DGR_DATABASE_ROUTING_STATE_PART)
// Routing state, construction overlays and grid encoding.
std::mutex mtx;

 unsigned long long ROUTE_PER_PIN;
 float VIA_TIMING_COST = 0.0;
 float GLOBAL_PARAM_CUDB1, GLOBAL_PARAM_CUDB2;

 int DIR, L, X, Y, XY, NET_NUM, PIN_NUM, *x_edge_len, *y_edge_len, *pin_acc_num, *pins;//DIR: direction of layer 0 in routing database
 int *x_grid_len, *y_grid_len;

// === Heterogeneous grid support ===
// Per-layer grid dimensions. For homogeneous designs, all entries equal X and Y.
// For heterogeneous designs (different die = different grid), each layer has its own dimensions.
 int *layer_X = nullptr;       // [L] per-layer X dimension
 int *layer_Y = nullptr;       // [L] per-layer Y dimension
 int *layer_XY = nullptr;      // [L] per-layer X*Y (cache)
 int *layer_offset = nullptr;  // [L+1] cumulative offset: layer_offset[l] = sum(layer_XY[i], i<l)
 int TOTAL_GRID_SIZE = 0;      // sum of all layer_XY[l], total number of grid cells
 int MAX_X = 0;               // max of all layer_X[l]
 int MAX_Y = 0;               // max of all layer_Y[l]
 bool hetero_grid = false;     // true when different dies have different grid sizes
 double unit_length_wire_cost, unit_via_cost, *unit_length_short_costs;
 float *vcost, *wcost, *capacity, *demand;
 float *history_cost = nullptr; // Negotiated congestion history per routing edge.
 float *tcost; //WCY: timing cost
 double *net_wns, *net_tns; //WCY: net slack info. net_tns is actually net tns per path.
 short *net_hpwl; //WCY: net hpwl
 double total_wirelength = 0;
 int total_via_count = 0;
 unsigned long long route_segment_append_fail_count = 0;
 bool three_d_enabled = false;
 int three_d_num_tiers = 0;
 int *three_d_layer_to_tier = nullptr;
 bool *three_d_is_hbt_entry_layer = nullptr;
 bool *three_d_allowed_tier_transition = nullptr;  // flattened [t1 * num_tiers + t2]
 float *three_d_transition_penalty = nullptr;      // flattened [t1 * num_tiers + t2]
 double *three_d_per_tier_wirelength = nullptr;
     int *three_d_layer_to_die = nullptr;
     int three_d_hbt_total = 0;
    // HBT instances already present in the input design.  They occupy physical
    // sites and count toward the contest's global HBT score, but do not appear
    // as movable die-crossing edges in the route graph.
     int three_d_hbt_fixed_count = 0;
    // Global HBT use is fixed input HBTs plus committed movable route-graph
    // HBT demand.  commit_via_demand() updates only the movable part while
    // admission, scoring, and reporting all observe this total.
     int three_d_hbt_used_count = 0;
     float three_d_hbt_via_penalty = 0.0f;
    // Per-position HBT edge resource model. Entry IDX(l,x,y) represents the
    // die-crossing transition from routing layer l to l+1 at coordinate (x,y).
     unsigned char *three_d_hbt_edge_legal = nullptr;
     float *three_d_hbt_edge_capacity = nullptr;
     float *three_d_hbt_edge_demand = nullptr;
     float *three_d_hbt_edge_reserved = nullptr;
     float *three_d_hbt_edge_cost = nullptr;
    // Ordinary same-die via resource.  IDX(l,x,y) represents the transition
    // from routing layer l to l+1.  Capacity is not LEF cut capacity; it is a
    // soft cut/enclosure proxy derived from the two adjacent GCells.  Demand
    // is rebuilt from the authoritative physical route graph.
     float *three_d_via_edge_capacity = nullptr;
     float *three_d_via_edge_demand = nullptr;
    // Optional offset-aware HBT endpoint. Entry IDX(l,x,y) is the lower/access
    // endpoint on layer l; upper_x/y gives the legal endpoint on layer l+1.
    // Aligned-grid configs set upper_x=x and upper_y=y.
     int *three_d_hbt_edge_upper_x = nullptr;
     int *three_d_hbt_edge_upper_y = nullptr;
     bool three_d_paired_hbt_assignment_enabled = false;
     bool three_d_backend_hbt_reselection_active = false;
    // selected_hbt_edges reserve sites only during abstract planning.  Once
    // the initial route is materialized, committed HBT demand is authoritative
    // and this flag is cleared together with the reservation array.
     bool three_d_hbt_reservations_active = false;
     int three_d_hbt_resource_phase =
        (int)f3dgr::HbtResourcePhase::Planning;
     int three_d_paired_hbt_assignment_total = 0;
     int *three_d_net_paired_hbt_start = nullptr;
     int *three_d_net_paired_hbt_count = nullptr;
     int *three_d_paired_hbt_lower_l = nullptr;
     int *three_d_paired_hbt_lower_x = nullptr;
     int *three_d_paired_hbt_lower_y = nullptr;
     int *three_d_paired_hbt_upper_x = nullptr;
     int *three_d_paired_hbt_upper_y = nullptr;
    // First-class inverse index for the paired-HBT assignment:
    // each legal HBT edge/site owns a compact list of net ids assigned to it.
     int three_d_hbt_site_assignment_total = 0;
     int *three_d_hbt_site_net_start = nullptr;
     int *three_d_hbt_site_net_count = nullptr;
     int *three_d_hbt_site_occupying_net = nullptr;
     int three_d_hbt_edge_legal_count = 0;
     int three_d_hbt_offset_edge_count = 0;
     double three_d_hbt_edge_capacity_total = 0.0;
     double three_d_hbt_edge_reserved_total = 0.0;
     int three_d_hbt_candidate_net_count = 0;
     int three_d_hbt_candidate_selected_count = 0;
     unsigned long long three_d_decomp_net_count = 0;
     unsigned long long three_d_decomp_multi_die_net_count = 0;
     unsigned long long three_d_decomp_single_die_escape_net_count = 0;
     unsigned long long three_d_decomp_single_die_lifted_edge_count = 0;
     unsigned long long three_d_decomp_die_local_tree_count = 0;
     unsigned long long three_d_decomp_hbt_bridge_plan_count = 0;
     unsigned long long ch_rsmt_topology_candidate_count = 0;
     unsigned long long ch_rsmt_ca_selected_net_count = 0;
    // Host-side 3-layer hybrid abstraction reservation map used during
    // net construction.  It models each die as one abstract routing layer and
    // lets HBT/pattern selection negotiate bottom/top die demand before the
    // full-stack layer assignment materializes the route.
    std::vector<double> three_d_abstract_die_demand;
    std::vector<double> three_d_abstract_die_capacity;
    std::vector<double> congestion_aware_rsmt_demand_snapshot;
    std::vector<double> congestion_aware_rsmt_capacity_snapshot;
    std::vector<double> congestion_aware_rsmt_h_demand_snapshot;
    std::vector<double> congestion_aware_rsmt_v_demand_snapshot;
    std::vector<double> congestion_aware_rsmt_h_capacity_snapshot;
    std::vector<double> congestion_aware_rsmt_v_capacity_snapshot;
    std::vector<float> congestion_aware_rsmt_layer_h_demand_snapshot;
    std::vector<float> congestion_aware_rsmt_layer_v_demand_snapshot;
    std::vector<int> congestion_aware_rsmt_incremental_demand_overlay;
    std::vector<int> congestion_aware_rsmt_incremental_h_demand_overlay;
    std::vector<int> congestion_aware_rsmt_incremental_v_demand_overlay;
    std::vector<int> congestion_aware_rsmt_incremental_layer_h_demand_overlay;
    std::vector<int> congestion_aware_rsmt_incremental_layer_v_demand_overlay;
    std::vector<double> congestion_aware_rsmt_h_demand_prefix;
    std::vector<double> congestion_aware_rsmt_v_demand_prefix;
    std::vector<double> congestion_aware_rsmt_h_capacity_prefix;
    std::vector<double> congestion_aware_rsmt_v_capacity_prefix;
    std::vector<int> congestion_aware_rsmt_h_overflow_prefix;
    std::vector<int> congestion_aware_rsmt_v_overflow_prefix;
    std::vector<int> congestion_aware_rsmt_h_target_pressure_prefix;
    std::vector<int> congestion_aware_rsmt_v_target_pressure_prefix;
    bool congestion_aware_rsmt_resource_prefix_ready = false;
    bool congestion_aware_rsmt_overflow_prefix_ready = false;
    bool congestion_aware_rsmt_target_pressure_prefix_ready = false;
    int three_d_abstract_die_count = 0;
    int three_d_abstract_gcell_y = 0;
    int congestion_aware_rsmt_snapshot_die_count = 0;
    int congestion_aware_rsmt_snapshot_gcell_y = 0;
    unsigned long long congestion_aware_rsmt_seeded_paths = 0;
    unsigned long long three_d_abstract_reserved_segments = 0;
    unsigned long long three_d_abstract_reserved_paths = 0;
    unsigned long long three_d_abstract_selected_l = 0;
    unsigned long long three_d_abstract_selected_z = 0;
    unsigned long long three_d_abstract_selected_3bend = 0;
    unsigned long long three_d_abstract_rsmt_edges = 0;
    unsigned long long three_d_abstract_hbt_attach_edges = 0;
    unsigned long long three_d_abstract_hbt_detour_edges = 0;
    double three_d_abstract_rsmt_cost = 0.0;
    double three_d_abstract_hbt_attach_cost = 0.0;
    double three_d_abstract_hbt_detour_cost = 0.0;
    unsigned long long three_d_layer_assignment_net_count = 0;
    unsigned long long three_d_layer_assignment_feasible_count = 0;
    unsigned long long three_d_layer_assignment_fallback_count = 0;
    unsigned long long three_d_layer_assignment_assigned_nodes = 0;
    unsigned long long three_d_layer_assignment_paired_hbt_nodes = 0;
    unsigned long long three_d_layer_assignment_bottom_nodes = 0;
    unsigned long long three_d_layer_assignment_top_nodes = 0;
    unsigned long long three_d_die_local_assignment_net_count = 0;
    unsigned long long three_d_die_local_assignment_feasible_count = 0;
    unsigned long long three_d_die_local_assignment_fallback_count = 0;
    unsigned long long three_d_die_local_assignment_components = 0;
    unsigned long long three_d_die_local_assignment_boundary_stitches = 0;
    unsigned long long three_d_die_local_problem_net_count = 0;
    unsigned long long three_d_die_local_problem_bottom_terminals = 0;
    unsigned long long three_d_die_local_problem_top_terminals = 0;
    unsigned long long three_d_die_local_problem_bottom_hbt_boundaries = 0;
    unsigned long long three_d_die_local_problem_top_hbt_boundaries = 0;
    unsigned long long three_d_die_local_problem_bottom_edges = 0;
    unsigned long long three_d_die_local_problem_top_edges = 0;

    static thread_local bool three_d_suppress_construction_global_accumulation = false;
    static thread_local bool congestion_aware_rsmt_baseline_feedback_mode = false;
    struct ThreeDConstructionGlobalAccumulationGuard {
        bool previous = false;
        explicit ThreeDConstructionGlobalAccumulationGuard(bool suppress) {
            previous = three_d_suppress_construction_global_accumulation;
            three_d_suppress_construction_global_accumulation = suppress;
        }
        ~ThreeDConstructionGlobalAccumulationGuard() {
            three_d_suppress_construction_global_accumulation = previous;
        }
    };
    struct CongestionAwareRsmtBaselineFeedbackGuard {
        bool previous = false;
        explicit CongestionAwareRsmtBaselineFeedbackGuard(bool enabled) {
            previous = congestion_aware_rsmt_baseline_feedback_mode;
            congestion_aware_rsmt_baseline_feedback_mode = enabled;
        }
        ~CongestionAwareRsmtBaselineFeedbackGuard() {
            congestion_aware_rsmt_baseline_feedback_mode = previous;
        }
    };

 int *routes, *timestamp, *pre_demand;
 unsigned char *routes_demand; //WCY: virtual demand factor for each route
 int *last, all_track_cnt, *idx2track;
 double *presum;
 double *tcost_presum; //WCY: presum for *tcost
 int *net_ids;
 double worst_wns, worst_tns, worst_wns_std, worst_tns_std; //WCY: Worst WNS for all the nets
 int max_grid_len; //WCY: Max grid length for all the x and y grids. In def unit.


int *net_ids_cpu;
int global_timestamp = 0;
vector<vector<int>> net_x_cpu, net_y_cpu;
vector<int> pin_cnt_sum_cpu;
vector<double> net_wns_cpu, net_tns_cpu; //WCY: used for *net_wns, *net_tns initializing
vector<short> net_hpwl_cpu;

// Layer / grid id contract (see docs/20260521_layer_index_contract.md):
// - `l` here is the internal route metal index in [0, L) where L = db::L - 1 at build time.
// - It matches `z` in encodings of the form z*X*Y + x*Y + y used with this X,Y.
// - db::capacity indexing uses an offset (+1) vs this `l` when copying from cap; do not mix db::L with L blindly.

inline int IDX(int l, int x, int y) {
    return layer_offset[l] + x * layer_Y[l] + y;
}

inline int canonical_grid_y() {
    return (MAX_Y > 0) ? MAX_Y : Y;
}

inline int XY_KEY(int x, int y) {
    return x * canonical_grid_y() + y;
}

inline int XY_KEY_x(int pos2D) {
    return pos2D / canonical_grid_y();
}

inline int XY_KEY_y(int pos2D) {
    return pos2D % canonical_grid_y();
}

inline bool IDX_in_bounds(int l, int x, int y) {
    return l >= 0 && l < L && x >= 0 && y >= 0 && x < layer_X[l] && y < layer_Y[l];
}

inline int IDX_from_pos2D(int l, int pos2D) {
    return IDX(l, XY_KEY_x(pos2D), XY_KEY_y(pos2D));
}

inline int IDX_layer(int idx) {
    if (!hetero_grid) return idx / (X * Y);
    int lo = 0, hi = L - 1;
    while (lo < hi) {
        int mid = (lo + hi + 1) / 2;
        if (layer_offset[mid] <= idx) lo = mid;
        else hi = mid - 1;
    }
    return lo;
}

inline int IDX_x(int idx, int l) {
    return (idx - layer_offset[l]) / layer_Y[l];
}

inline int IDX_y(int idx, int l) {
    return (idx - layer_offset[l]) % layer_Y[l];
}

inline int IDX_pos2D(int idx, int l) {
    return XY_KEY(IDX_x(idx, l), IDX_y(idx, l));
}

inline GridCoord IDX_decode(int idx) {
    int l = IDX_layer(idx);
    int local = idx - layer_offset[l];
    return {l, local / layer_Y[l], local % layer_Y[l]};
}
#define THREAD_NUM 512
#define BLOCK_NUM(n) ((n) / THREAD_NUM + 1)
#define BLOCK_CNT(tot, thread_cnt) ((tot) / (thread_cnt) + ((tot) % (thread_cnt) > 0))
#define INF 1e22
#define Z_DETOUR_RATIO 0.25f

#endif  // F3DGR_DATABASE_ROUTING_STATE_PART

#if defined(F3DGR_DATABASE_LAYER_INDEX_MAPPING_PART)
// Database-to-route layer and pin index conversion.
// Map cap/db layer index to internal route layer index used by IDX(l,x,y) and DP tensors.
// Contract:
// - internal route capacity[route_l] comes from db::capacity[route_l + 1].
// - db layer 0 pins are anchored onto the lowest routing layer (route_l = 0).
// - db layers >= 1 map to route_l = l_db - 1.
inline int map_db_layer_to_route_layer(int l_db) {
#ifndef NDEBUG
    assert(db::L > 0);
    assert(L == db::L - 1);
    assert(l_db >= 0 && l_db < db::L);
#endif
    if (L <= 0) return 0;
    if (l_db <= 0) return 0;
    if (l_db >= db::L) return L - 1;
    return min(L - 1, l_db - 1);
}

inline int map_db_encoded_pin_to_route_encoded(int encoded_db) {
    const auto d = layer_index::decode_node(encoded_db, X, Y);
#ifndef NDEBUG
    layer_index::assert_valid_encoded(encoded_db, X, Y, db::L, "map_db_encoded_pin_to_route_encoded input");
#endif
    const int route_l = map_db_layer_to_route_layer(d.z);
    if (!IDX_in_bounds(route_l, d.x, d.y)) {
        std::ostringstream oss;
        oss << "pin (" << d.x << "," << d.y << ") on db layer " << d.z
            << " maps outside route layer " << route_l << " grid "
            << layer_X[route_l] << "x" << layer_Y[route_l];
        throw std::runtime_error(oss.str());
    }
    const int encoded_route = IDX(route_l, d.x, d.y);
#ifndef NDEBUG
    GridCoord gc = IDX_decode(encoded_route);
    assert(gc.l == route_l && gc.x == d.x && gc.y == d.y);
#endif
    return encoded_route;
}

#endif  // F3DGR_DATABASE_LAYER_INDEX_MAPPING_PART

#if defined(F3DGR_DATABASE_ROUTING_NET_VALUES_PART)
// Routing net values and per-net construction state.
void build_routing_database();

struct net {
    void construct_rsmt(bool grouped_handoff_only = false);
    void calc_hpwl();

    int minx, maxx, miny, maxy, hpwl, original_net_id;
    // Immutable ownership copied from the imported testcase net.  Stage 1
    // must build this routing transaction on exactly this die; a negative
    // value is reserved for legacy inputs that do not provide die metadata.
    int input_die = -1;
    bool input_is_presplit = false;
    vector<unsigned char> layer_edge_costs;
    vector<int> pins;
    // Physical pin encodings in the original db layer domain (includes metal1).
    // Kept aligned 1:1 with `pins` after db->route normalization so output can emit
    // exact pin-access stubs without re-inferring native layers from geometry.
    vector<int> pins_db_encoded;
    // A coarse initial tree owns its actual planar handoff, without an early
    // physical-layer skeleton. The selected topology is retained only until
    // a consumer either accepts that handoff or requests legacy materialization.
    bool initial_grouped_handoff_ready = false;
    vector<vector<int>> initial_grouped_handoff_graph;
    vector<vector<int>> rsmt;
    vector<pair<int, int>> rsmt_h_segments, rsmt_v_segments;
    // Mainline 3.5: parallel to rsmt_h_segments / rsmt_v_segments (same length each); route_l for intra-layer segments only.
    vector<int> rsmt_h_segment_route_layer, rsmt_v_segment_route_layer;
    // Cross-layer tree edges (same pos2D), full encoded endpoints — not folded into 2D h/v segments.
    vector<pair<int, int>> rsmt_via_endpoints_encoded;
    struct PinAccessEndpoint {
        int pin_db_encoded = -1;      // physical pin in db layer numbering
        int pin_route_encoded = -1;    // same pin mapped into route layer numbering
        int native_db_layer = -1;     // db z of the physical pin
        int native_route_layer = -1;   // mapped route z used during DP/tree build
        int tree_node_id = -1;        // skeleton node chosen to represent this pin access
        int assigned_route_layer = -1; // final DP-assigned layer for that tree node
        int assigned_tree_encoded = -1; // layer_index::encode_node(assigned_route_layer, pos2D, X, Y)
    };
    vector<PinAccessEndpoint> pin_access_endpoints;
    vector<int> points;
    int driver_pin; //WCY: driver pin loc
    int driver_pin_db_encoded = -1;

    flute::Tree tree;
    unordered_map<int, int> layer;

    struct LayerLocalNode {
        int route_l;
        int pos2D;
        bool is_pin;
    };
    struct LayerLocalEdge {
        int route_l;
        int u2d;
        int v2d;
        bool is_fallback;
    };
    struct H3DTopologyTransition {
        int from_node = -1;
        int to_node = -1;
        int from_die = -1;
        int to_die = -1;
        int hbt_candidate_hint_index = -1;
        int pos2D = -1;
    };
    struct DieLocalProblem {
        int die = -1;
        vector<int> layers;
        vector<int> terminal_pos2d;
        vector<int> hbt_boundary_pos2d;
        vector<LayerLocalEdge> rsmt_edges;
        vector<int> assigned_skeleton_nodes;
        bool has_hbt_boundary = false;
        bool layer_assignment_ready = false;
    };
    // Mainline 2.2 intermediate result: per-layer 2D initialization skeleton.
    vector<vector<LayerLocalNode>> layer_rsmt_nodes;
    vector<vector<LayerLocalEdge>> layer_rsmt_edges;
    vector<char> layer_has_tree;
    // Explicit die-local subproblems between selected/paired HBT and skeleton DP.
    // They expose bottom/top terminals and HBT boundaries as first-class state so
    // later layer assignment and validator hooks do not have to infer them from
    // the monolithic skeleton.
    vector<DieLocalProblem> die_local_problems;

    struct SkeletonNode {
        int global_id;
        int route_l;
        int pos2D;
        bool is_pin;
        bool is_driver;
        bool is_paired_hbt;
    };
    struct SkeletonEdge {
        int u;
        int v;
        // 0: intra (same-layer compressed Manhattan edge), 1: via candidate, 2: bridge_path (chosen by 2.4 merge)
        int type;
        bool die_change;
        bool cross_tier;
    };
    struct HBTEdgeCandidate {
        int lower_l = -1;
        int upper_l = -1;
        int x = -1;
        int y = -1;
        int pos2D = -1;
        int upper_x = -1;
        int upper_y = -1;
        int upper_pos2D = -1;
        double cost = INF;
        bool materialize = true;
        int abstract_pattern_kind = 0; // 0=L, 1=Z, 2=3-bend on 3-layer abstraction
        double abstract_intra_cost = 0.0;
        double abstract_hbt_cost = 0.0;
        double abstract_congestion_cost = 0.0;
        double abstract_hbt_opportunity_cost = 0.0;
        double abstract_hbt_search_hint = 0.0;
        double abstract_hbt_access_wire_cost = 0.0;
        double abstract_hbt_site_scarcity_cost = 0.0;
        double abstract_hbt_ordinary_via_shadow_cost = 0.0;
        double abstract_hbt_timing_cost = 0.0;
        double abstract_hbt_drt_proxy_cost = 0.0;
        bool abstract_hbt_access_wire_available = false;
        bool abstract_hbt_site_scarcity_available = false;
        bool abstract_hbt_ordinary_via_shadow_available = false;
        bool abstract_hbt_timing_available = false;
        bool abstract_hbt_drt_proxy_available = false;
        // Exact planar geometries selected by Abstract Pattern.  A pattern
        // label is not a route: these vertex sequences are the hand-off
        // contract consumed by 3D Layer Assignment/basic materialization.  Coordinates
        // stay in the common GCell XY domain; Initial remains responsible for
        // jointly choosing physical metal layers and ordinary-via spans.
        int abstract_lower_pattern_kind = -1;
        int abstract_upper_pattern_kind = -1;
        vector<pair<int, int>> abstract_lower_attach_path;
        vector<pair<int, int>> abstract_upper_attach_path;
        // For a paired 0->2 escape this is the complete borrowed-die
        // polyline between the two HBTs.  It is duplicated on the pair so an
        // HBT relocation/copy cannot silently separate the sites from the
        // geometry that was scored.
        int abstract_pair_detour_die = -1;
        int abstract_pair_detour_pattern_kind = -1;
        vector<pair<int, int>> abstract_pair_detour_path;
    };
    struct HybridAbstractTerminal {
        int abstract_layer = -1; // 0=bottom die, 1=HBT/bonding, 2=top die
        int die = -1;
        int full_l = -1;
        int pos2D = -1;
        bool is_pin = false;
        bool is_paired_hbt = false;
    };
    struct HybridAbstractEdge {
        int from_terminal = -1;
        int to_terminal = -1;
        int kind = 0; // 0=intra-die, 1=HBT
        int pattern_kind = 0;
        double cost = 0.0;
        int reserve_class = 0; // 0=RSMT, 1=HBT attach, 2=HBT detour, 3+=unreserved graph edge
        // Complete selected planar geometry.  Empty is legal only for an HBT
        // transition or for legacy metadata that never claimed a planar
        // Pattern route.
        vector<pair<int, int>> abstract_path;
    };
    struct CoarseLayerSupplyProfile {
        struct UnitStep {
            int die = -1;
            int from_x = -1;
            int from_y = -1;
            int to_x = -1;
            int to_y = -1;
            int preferred_direction = -1;
            int coarse_resource_index = -1;
            vector<unsigned char> feasible_layers;
            vector<double> capacity_by_layer;
            vector<double> demand_by_layer;
            // Physical wire demand is layer-dependent for NDR nets.  This
            // vector is aligned with the routing-layer index and is the
            // exact demand used when this unit step is lifted onto a layer.
            vector<double> route_demand_by_layer;
            // Stage-2 collapsed demand committed on this coarse resource.
            // It is retained separately from route_demand_by_layer so LA can
            // verify the handoff without treating a fractional/minimum
            // coarse value as a physical-layer wire demand.
            double coarse_route_demand = 0.0;
            double endpoint_via_access_risk = 0.0;
        };

        // A published profile is read-only. Net checkpoints and the physical
        // LA graph share its storage; producers edit a private vector, then
        // publish a new value. Mutable references never escape this interface.
        class UnitSteps {
            using Storage = vector<UnitStep>;
            std::shared_ptr<const Storage> storage_;
            const Storage& values() const {
                static const Storage empty;
                return storage_ ? *storage_ : empty;
            }
        public:
            UnitSteps() = default;
            UnitSteps(Storage steps)
                : storage_(std::make_shared<const Storage>(std::move(steps))) {}
            UnitSteps& operator=(Storage steps) {
                storage_ = std::make_shared<const Storage>(std::move(steps));
                return *this;
            }
            bool empty() const { return values().empty(); }
            std::size_t size() const { return values().size(); }
            const UnitStep& operator[](std::size_t i) const { return values()[i]; }
            const UnitStep& front() const { return values().front(); }
            const UnitStep& back() const { return values().back(); }
            auto begin() const { return values().begin(); }
            auto end() const { return values().end(); }
            auto rbegin() const { return values().rbegin(); }
            auto rend() const { return values().rend(); }
            Storage copy() const { return values(); }
            void clear() { storage_.reset(); }
            bool sharesStorageWith(const UnitSteps& other) const {
                return storage_ == other.storage_;
            }
        };

        vector<unsigned char> feasible_layers;
        vector<double> capacity_by_layer;
        vector<double> demand_by_layer;
        int preferred_direction = -1;
        double endpoint_via_access_risk = 0.0;
        // Exact demand owned by this input-net edge for each rasterized
        // coarse step.  Global demand_by_layer is a supply-state snapshot and
        // cannot be used to reconstruct an NDR route transaction.
        vector<double> route_step_demands;
        // Authoritative ordered unit-GCell path consumed by Layer Assignment.
        // The compressed HybridAbstractEdge::abstract_path is a guide/output
        // view only; it must never remove an interior layer decision point.
        UnitSteps route_steps;
    };
    vector<HybridAbstractTerminal> hybrid_abstract_terminals;
    vector<HybridAbstractEdge> hybrid_abstract_edges;
    // Stage-2 liftability contract, aligned 1:1 with
    // hybrid_abstract_edges.  Portal entries intentionally have an empty
    // feasible-layer mask; planar entries preserve per-physical-layer supply
    // instead of exposing only one collapsed capacity number.
    vector<CoarseLayerSupplyProfile> hybrid_abstract_layer_supply_profiles;
    // Grouped publishes one checked physical-LA input. Copies of a net share
    // the immutable topology; physical prices remain owned by the live ledger.
    std::shared_ptr<const graph::initial_route_detail::FrozenGroupPhysicalGraphCpu>
        grouped_physical_handoff;
    array<int, 3> hybrid_abstract_selected_pattern_count = {0, 0, 0};
    int hybrid_abstract_active_die_count = 0;
    int hybrid_abstract_candidate_count = 0;
    int hybrid_abstract_selected_hbt_count = 0;
    double hybrid_abstract_selected_cost = 0.0;
    vector<HBTEdgeCandidate> hbt_edge_candidates;
    vector<HBTEdgeCandidate> selected_hbt_edges;
    vector<HBTEdgeCandidate> forced_hbt_edges;
    // Authoritative stage-one result.  Legacy layer_rsmt_* and
    // h3d_topology_transitions are compatibility views for the current
    // materializer and abstract rerouter while they migrate to this contract.
    f3dgr::ch_rsmt::CongestionHbtAwareTree ch_rsmt_plan;
    vector<H3DTopologyTransition> h3d_topology_transitions;
    struct ForcedHBTEscapePair {
        int first_edge = -1;
        int second_edge = -1;
        int hotspot_die = -1;
        int hotspot_pos2D = -1;
        int hotspot_axis = -1;
        double hotspot_ratio = 0.0;
    };
    vector<ForcedHBTEscapePair> forced_hbt_escape_pairs;
    bool has_forced_hbt_edges = false;
    int forced_hbt_escape_hotspot_die = -1;
    int forced_hbt_escape_hotspot_pos2D = -1;
    int forced_hbt_escape_hotspot_axis = -1;
    double forced_hbt_escape_hotspot_ratio = 0.0;
    vector<SkeletonNode> skeleton_nodes;
    vector<SkeletonEdge> skeleton_edges;
    unordered_map<unsigned long long, int> node_key_to_id;
    // Mainline 2.5 stable intermediate outputs for downstream (mainline 3) consumption.
    vector<vector<int>> skeleton_adj;      // undirected node adjacency by global_id
    int skeleton_root = -1;                // driver-rooted if available, otherwise 0 when non-empty
    vector<int> skeleton_parent;           // rooted tree parent (-1 for root, -2 for unreachable)
    vector<vector<int>> skeleton_children; // rooted tree children
    vector<int> skeleton_tree_order;       // BFS order from root
    bool skeleton_is_connected = false;
    bool skeleton_is_tree = false;
    int skeleton_pin_node_count = 0;
    int skeleton_via_edge_count = 0;
    int skeleton_bridge_edge_count = 0;

    // Mainline 3.2 conservative tree-DP artifacts (on skeleton tree only).
    // dp state index: node_id * L + layer.
    vector<double> skeleton_dp_cost;
    vector<int> skeleton_dp_hbt_used;
    // For each parent node u, each child index ci in skeleton_children[u], and each parent layer l:
    // stores chosen child layer for argmin transition.
    vector<int> skeleton_dp_choice_offset;
    vector<int> skeleton_dp_child_layer_choice;
    vector<int> skeleton_dp_assigned_layer;
    int skeleton_dp_root_layer = -1;
    double skeleton_dp_total_cost = INF;
    int skeleton_dp_total_hbt = 0;
    bool skeleton_dp_feasible = false;
};
vector<net> nets;

#endif  // F3DGR_DATABASE_ROUTING_NET_VALUES_PART

#if defined(F3DGR_DATABASE_ROUTE_STATE_AUTHORITY_PART)
// Route mutation authority and serialized head bounds.
static bool three_d_physical_demand_authoritative = false;


static inline void mark_three_d_route_slots_mutated_cpu(
    const char *reason) {
    if (!three_d_enabled) return;
    three_d_physical_demand_authoritative = false;
    string reason_name = reason != nullptr ? reason : "unknown";
    bool hot_commit =
        reason_name == "stage3_route_commit" ||
        reason_name == "full_stack_pattern_accept";
    bool verbose_hot_commit =
        std::getenv("MYGR_VERBOSE_ROUTE_COMMIT_LOG") != nullptr;
    if (LOG && (!hot_commit || verbose_hot_commit)) {
        printf("    [3d-demand-state] route_slots_mutated reason=%s physical_authoritative=0\n",
               reason_name.c_str());
        fflush(stdout);
    }
}

static inline void mark_three_d_route_state_dirty_db_net_cpu(
    int db_net_id,
    bool mark_canonical_graph = true) {
    if (db_net_id >= 0 && mark_canonical_graph)
        canonical_route_graph_mark_dirty_db_net_cpu(db_net_id);
}


static inline int clamp_route_head_cpu(const int *net_routes, int pin_cnt) {
    long long cap_ll = (long long)pin_cnt * (long long)ROUTE_PER_PIN;
    int cap = (cap_ll > (long long)INT_MAX) ? INT_MAX : (int)cap_ll;
    int h = net_routes[0];
    if (h < 1) return 1;
    if (h > cap) h = cap;
    if (((h - 1) & 1) != 0) h--;
    return max(1, h);
}

#endif  // F3DGR_DATABASE_ROUTE_STATE_AUTHORITY_PART

#if defined(F3DGR_DATABASE_CANONICAL_ROUTE_GRAPH_RUNTIME_PART)
// Canonical route graph refresh, route projection and output guards.
static CanonicalRouteGraphCpu canonical_route_graph_cpu;

static inline bool canonical_route_graph_edge_reroutable_by_rrr_cpu(
    const CanonicalRouteGraphEdgeCpu &edge) {
    if (!edge.active || !edge.demand_bearing || edge.slot < 1)
        return false;
    switch (edge.kind) {
    case CanonicalRouteGraphEdgeKindCpu::Wire:
    case CanonicalRouteGraphEdgeKindCpu::Via:
    case CanonicalRouteGraphEdgeKindCpu::Hbt:
        return true;
    case CanonicalRouteGraphEdgeKindCpu::PinAccessStub:
    default:
        return false;
    }
}

static inline unsigned long long canonical_route_graph_pair_key_cpu(
    int p0,
    int p1) {
    unsigned int lo = (unsigned int)min(p0, p1);
    unsigned int hi = (unsigned int)max(p0, p1);
    return ((unsigned long long)lo << 32) | (unsigned long long)hi;
}


static inline bool canonical_route_graph_pin_db_endpoint_cpu(
    int db_net_id,
    int db_encoded) {
    if (db_net_id < 0 || db_net_id >= (int)db::nets.size() ||
        db_encoded < 0)
        return false;
    const auto &dbnet = db::nets[db_net_id];
    for (int pin : dbnet.pins)
        if (pin == db_encoded) return true;
    for (int pin : dbnet.validation_pins)
        if (pin == db_encoded) return true;
    return false;
}

static inline bool canonical_route_graph_pin_access_stub_pair_cpu(
    int db_net_id,
    int p0,
    int p1) {
    if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE || p1 >= TOTAL_GRID_SIZE)
        return false;
    GridCoord c0 = IDX_decode(p0);
    GridCoord c1 = IDX_decode(p1);
    if (c0.x != c1.x || c0.y != c1.y || c0.l == c1.l)
        return false;
    auto to_db = [] (const GridCoord &gc) {
        int db_l = gc.l + 1;
        if (db_l < 0 || db_l >= db::L) return -1;
        return layer_index::encode_node(db_l, gc.x * Y + gc.y, X, Y);
    };
    int db0 = to_db(c0);
    int db1 = to_db(c1);
    return canonical_route_graph_pin_db_endpoint_cpu(db_net_id, db0) ||
           canonical_route_graph_pin_db_endpoint_cpu(db_net_id, db1);
}

static inline bool canonical_route_graph_hbt_pair_cpu(
    int net_id,
    int p0,
    int p1) {
    if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE || p1 >= TOTAL_GRID_SIZE)
        return false;
    GridCoord c0 = IDX_decode(p0);
    GridCoord c1 = IDX_decode(p1);
    if (c0.l == c1.l) return false;
    unordered_set<string> observed;
    observe_paired_hbt_crossings_for_route_pair_cpu(net_id, p0, p1, observed);
    return !observed.empty();
}

static inline CanonicalRouteGraphEdgeKindCpu
canonical_route_graph_classify_edge_cpu(
    int net_id,
    int db_net_id,
    int p0,
    int p1) {
    // A cross-die terminal is still an HBT resource.  Test HBT geometry before
    // the endpoint-based pin-stub classifier so an HBT incident to a physical
    // pin cannot disappear from the unit-capacity demand ledger.
    if (canonical_route_graph_hbt_pair_cpu(net_id, p0, p1))
        return CanonicalRouteGraphEdgeKindCpu::Hbt;
    if (canonical_route_graph_pin_access_stub_pair_cpu(db_net_id, p0, p1))
        return CanonicalRouteGraphEdgeKindCpu::PinAccessStub;
    if (p0 >= 0 && p1 >= 0 && p0 < TOTAL_GRID_SIZE && p1 < TOTAL_GRID_SIZE) {
        GridCoord c0 = IDX_decode(p0);
        GridCoord c1 = IDX_decode(p1);
        if (c0.l != c1.l) return CanonicalRouteGraphEdgeKindCpu::Via;
    }
    return CanonicalRouteGraphEdgeKindCpu::Wire;
}

static inline void canonical_route_graph_mark_dirty_net_cpu(int net_id) {
    if (!three_d_enabled || net_id < 0 || net_id >= NET_NUM) return;
    auto &g = canonical_route_graph_cpu;
    if ((int)g.dirty_net_mark.size() != NET_NUM)
        g.dirty_net_mark.assign(max(0, NET_NUM), 0);
    if (g.dirty_net_mark[net_id]) return;
    g.dirty_net_mark[net_id] = 1;
    g.dirty_nets.push_back(net_id);
}

static inline void canonical_route_graph_mark_dirty_db_net_cpu(int db_net_id) {
    if (!three_d_enabled || db_net_id < 0 ||
        db_net_id >= (int)db::nets.size())
        return;
    const auto &dbnet = db::nets[db_net_id];
    for (int net_id : dbnet.subnets)
        canonical_route_graph_mark_dirty_net_cpu(net_id);
}

static inline void canonical_route_graph_mark_full_rebuild_required_cpu(
    const char *reason) {
    if (!three_d_enabled) return;
    auto &g = canonical_route_graph_cpu;
    g.full_rebuild_required = true;
    g.dirty_all = true;
    if (LOG) {
        printf("    [canonical-route-graph] full_rebuild_required reason=%s\n",
               reason != nullptr ? reason : "unknown");
        fflush(stdout);
    }
}

static inline void canonical_route_graph_clear_dirty_cpu() {
    auto &g = canonical_route_graph_cpu;
    for (int net_id : g.dirty_nets)
        if (net_id >= 0 && net_id < (int)g.dirty_net_mark.size())
            g.dirty_net_mark[net_id] = 0;
    g.dirty_nets.clear();
    g.dirty_all = false;
}

static inline bool canonical_route_graph_set_edge_geometry_cpu(
    CanonicalRouteGraphEdgeCpu &edge) {
    if (edge.p0 < 0 || edge.p1 < 0 ||
        edge.p0 >= TOTAL_GRID_SIZE || edge.p1 >= TOTAL_GRID_SIZE)
        return false;
    GridCoord c0 = IDX_decode(edge.p0);
    GridCoord c1 = IDX_decode(edge.p1);
    if (c0.l != c1.l || (c0.x != c1.x && c0.y != c1.y))
        return false;
    edge.l = c0.l;
    edge.x0 = c0.x;
    edge.y0 = c0.y;
    edge.x1 = c1.x;
    edge.y1 = c1.y;
    return true;
}

static inline void canonical_route_graph_add_gcell_refs_cpu(
    CanonicalRouteGraphEdgeCpu &edge,
    const HostEdgeCostCache &cache) {
    if (!canonical_route_graph_set_edge_geometry_cpu(edge))
        return;
    GridCoord c0 = IDX_decode(edge.p0);
    GridCoord c1 = IDX_decode(edge.p1);
    auto add_idx = [&] (int idx) {
        int gidx = gcell_idx_for_route_edge_cpu(
            idx, cache, canonical_route_graph_cpu.gcell_y);
        if (gidx < 0 ||
            gidx >= (int)canonical_route_graph_cpu.gcell_to_edges.size())
            return;
        if (edge.gcell_indices.empty() ||
            edge.gcell_indices.back() != gidx)
            edge.gcell_indices.push_back(gidx);
    };
    if (c0.x != c1.x) {
        int lo = min(c0.x, c1.x);
        int hi = max(c0.x, c1.x);
        for (int x = lo; x < hi; ++x)
            add_idx(IDX(c0.l, x, c0.y));
    } else if (c0.y != c1.y) {
        int lo = min(c0.y, c1.y);
        int hi = max(c0.y, c1.y);
        for (int y = lo; y < hi; ++y)
            add_idx(IDX(c0.l, c0.x, y));
    }
}

static inline void canonical_route_graph_add_edge_cpu(
    int net_id,
    int slot,
    int p0,
    int p1,
    unsigned char demand_factor,
    const HostEdgeCostCache &cache) {
    if (net_id < 0 || net_id >= NET_NUM || net_id >= (int)nets.size() ||
        p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE ||
        p1 >= TOTAL_GRID_SIZE ||
        !route_pair_geometry_legal_cpu(p0, p1))
        return;
    auto &g = canonical_route_graph_cpu;
    if ((int)g.net_to_edges.size() != NET_NUM)
        g.net_to_edges.assign(max(0, NET_NUM), {});
    CanonicalRouteGraphEdgeCpu edge;
    edge.edge_id = (int)g.edges.size();
    edge.net_id = net_id;
    edge.db_net_id = nets[net_id].original_net_id;
    edge.slot = slot;
    edge.p0 = p0;
    edge.p1 = p1;
    edge.kind = canonical_route_graph_classify_edge_cpu(
        net_id, edge.db_net_id, p0, p1);
    edge.demand_factor = demand_factor;
    edge.active = true;
    // Pin-access stubs consume the same physical resources as every other
    // routing segment.  There is no zero-demand connectivity overlay.
    edge.demand_bearing = demand_factor > 0;
    canonical_route_graph_add_gcell_refs_cpu(edge, cache);
    g.edges.push_back(edge);
    g.net_to_edges[net_id].push_back(edge.edge_id);
    if (canonical_route_graph_edge_reroutable_by_rrr_cpu(g.edges.back()))
        g.reroutable_edge_ids.push_back(edge.edge_id);
    for (int gidx : g.edges.back().gcell_indices) {
        if (gidx >= 0 && gidx < (int)g.gcell_to_edges.size())
            g.gcell_to_edges[gidx].push_back(edge.edge_id);
    }
}

static inline void canonical_route_graph_add_route_slot_edge_cpu(
    int net_id,
    int slot,
    int p0,
    int p1,
    unsigned char demand_factor,
    const HostEdgeCostCache &cache) {
    canonical_route_graph_add_edge_cpu(
        net_id, slot, p0, p1, demand_factor, cache);
}


static inline int canonical_route_graph_refresh_net_route_slots_cpu(
    int net_id) {
    auto &g = canonical_route_graph_cpu;
    if (!three_d_enabled || net_id < 0 || net_id >= NET_NUM ||
        net_id >= (int)nets.size() || routes == nullptr ||
        routes_demand == nullptr)
        return 0;
    if ((int)g.net_to_edges.size() != NET_NUM)
        g.net_to_edges.assign(max(0, NET_NUM), {});
    for (int edge_id : g.net_to_edges[net_id]) {
        if (edge_id >= 0 && edge_id < (int)g.edges.size() &&
            g.edges[edge_id].active) {
            g.edges[edge_id].active = false;
            g.inactive_edges++;
        }
    }
    g.net_to_edges[net_id].clear();
    int pin_begin = pin_cnt_sum_cpu[net_id];
    int pin_end = pin_cnt_sum_cpu[net_id + 1];
    int pin_cnt = pin_end - pin_begin;
    if (pin_cnt <= 0) return 0;
    int *net_routes = routes + pin_begin * ROUTE_PER_PIN;
    unsigned char *net_routes_demand =
        routes_demand + pin_begin * ROUTE_PER_PIN;
    int hi = clamp_route_head_cpu(net_routes, pin_cnt);
    const HostEdgeCostCache &cache = ensure_host_edge_cost_cache_cpu();
    int route_slot_pairs = 0;
    for (int slot = 1; slot + 1 < hi; slot += 2) {
        unsigned char demand_factor = route_pair_openroad_demand_factor_cpu(
            net_id, net_routes[slot], net_routes[slot + 1],
            net_routes_demand[slot]);
        net_routes_demand[slot] = demand_factor;
        canonical_route_graph_add_route_slot_edge_cpu(
            net_id, slot, net_routes[slot], net_routes[slot + 1],
            demand_factor, cache);
        route_slot_pairs++;
    }
    return route_slot_pairs;
}


static inline void canonical_route_graph_rebuild_from_route_slots_cpu(
    const char *phase = "full_rebuild") {
    auto &g = canonical_route_graph_cpu;
    g.initialized = true;
    g.full_rebuild_required = false;
    g.dirty_all = false;
    g.gcell_y = max(1, canonical_grid_y());
    int gcell_count = max(0, MAX_X * g.gcell_y);
    g.edges.clear();
    g.net_to_edges.assign(max(0, NET_NUM), {});
    g.gcell_to_edges.assign(gcell_count, {});
    g.reroutable_edge_ids.clear();
    g.inactive_edges = 0;
    g.epoch++;
    g.full_rebuilds++;
    canonical_route_graph_clear_dirty_cpu();
    if (!three_d_enabled || NET_NUM <= 0 || routes == nullptr ||
        routes_demand == nullptr)
        return;
    g.edges.reserve(320000);
    for (int net_id = 0; net_id < NET_NUM; ++net_id)
        canonical_route_graph_refresh_net_route_slots_cpu(net_id);
    if (LOG) {
        long long active_edges = 0;
        long long wire_edges = 0;
        long long hbt_edges = 0;
        long long pin_stub_edges = 0;
        for (const auto &edge : g.edges) {
            if (!edge.active) continue;
            active_edges++;
            if (edge.kind == CanonicalRouteGraphEdgeKindCpu::Wire)
                wire_edges++;
            else if (edge.kind == CanonicalRouteGraphEdgeKindCpu::Hbt)
                hbt_edges++;
            else if (edge.kind ==
                     CanonicalRouteGraphEdgeKindCpu::PinAccessStub)
                pin_stub_edges++;
        }
        printf("    [canonical-route-graph] phase=%s full_rebuild=1 epoch=%lld active_edges=%lld wire=%lld hbt=%lld pin_stub=%lld reroutable_edges=%zu gcells=%zu\n",
               phase != nullptr ? phase : "unknown",
               g.epoch, active_edges,
               wire_edges, hbt_edges, pin_stub_edges,
               g.reroutable_edge_ids.size(),
               g.gcell_to_edges.size());
        fflush(stdout);
    }
}

static inline void canonical_route_graph_refresh_dirty_cpu(
    const char *phase = "dirty_refresh") {
    auto &g = canonical_route_graph_cpu;
    if (!three_d_enabled || !g.initialized || g.full_rebuild_required ||
        g.dirty_all || g.gcell_y != max(1, canonical_grid_y())) {
        canonical_route_graph_rebuild_from_route_slots_cpu(phase);
        return;
    }
    if (g.dirty_nets.empty()) return;
    vector<int> dirty = g.dirty_nets;
    canonical_route_graph_clear_dirty_cpu();
    int refreshed = 0;
    for (int net_id : dirty) {
        if (net_id < 0 || net_id >= NET_NUM) continue;
        canonical_route_graph_refresh_net_route_slots_cpu(net_id);
        refreshed++;
    }
    g.epoch++;
    g.dirty_refreshes++;
    if (g.inactive_edges > (long long)g.edges.size() / 2)
        canonical_route_graph_mark_full_rebuild_required_cpu(
            "inactive_edge_compaction");
    if (LOG && refreshed > 0) {
        printf("    [canonical-route-graph] phase=%s dirty_refresh=1 epoch=%lld nets=%d inactive_edges=%lld total_edges=%zu reroutable_edges=%zu\n",
               phase != nullptr ? phase : "unknown", g.epoch, refreshed,
               g.inactive_edges, g.edges.size(),
               g.reroutable_edge_ids.size());
        fflush(stdout);
    }
}

static inline const CanonicalRouteGraphCpu&
ensure_canonical_route_graph_current_cpu(
    const char *phase = "ensure_current") {
    canonical_route_graph_refresh_dirty_cpu(phase);
    return canonical_route_graph_cpu;
}

static inline const CanonicalRouteGraphEdgeCpu*
canonical_route_graph_edge_for_prepare_cpu(
    int edge_id,
    int net_id,
    const char *phase = "p1_prepare_graph_edge") {
    const CanonicalRouteGraphCpu &g =
        ensure_canonical_route_graph_current_cpu(phase);
    if (edge_id < 0 || edge_id >= (int)g.edges.size())
        return nullptr;
    const CanonicalRouteGraphEdgeCpu &edge = g.edges[edge_id];
    if (edge.net_id != net_id ||
        !canonical_route_graph_edge_reroutable_by_rrr_cpu(edge))
        return nullptr;
    return &edge;
}

static inline void canonical_route_graph_collect_net_active_edges_cpu(
    int net_id,
    vector<int> &edge_ids,
    bool reroutable_only = false,
    const char *phase = "p1_prepare_graph_edges") {
    edge_ids.clear();
    const CanonicalRouteGraphCpu &g =
        ensure_canonical_route_graph_current_cpu(phase);
    if (net_id < 0 || net_id >= (int)g.net_to_edges.size())
        return;
    const auto &net_edges = g.net_to_edges[net_id];
    edge_ids.reserve(net_edges.size());
    for (int edge_id : net_edges) {
        if (edge_id < 0 || edge_id >= (int)g.edges.size())
            continue;
        const CanonicalRouteGraphEdgeCpu &edge = g.edges[edge_id];
        if (!edge.active || edge.net_id != net_id ||
            edge.p0 < 0 || edge.p1 < 0 ||
            edge.p0 >= TOTAL_GRID_SIZE || edge.p1 >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(edge.p0, edge.p1))
            continue;
        if (reroutable_only &&
            !canonical_route_graph_edge_reroutable_by_rrr_cpu(edge))
            continue;
        edge_ids.push_back(edge_id);
    }
}

static inline bool canonical_route_graph_build_replaced_pairs_after_cpu(
    int net_id,
    const vector<int> &replace_edge_ids,
    const vector<pair<int, int>> &replacement_pairs,
    vector<pair<int, int>> &route_pairs_after,
    const char *phase = "p1_graph_replacement_pairs_after",
    const CanonicalRouteGraphCpu *route_graph_snapshot = nullptr,
    bool allow_empty = false) {
    route_pairs_after.clear();
    if (!three_d_enabled || net_id < 0 || net_id >= NET_NUM)
        return false;
    vector<int> replaced = replace_edge_ids;
    sort(replaced.begin(), replaced.end());
    replaced.erase(unique(replaced.begin(), replaced.end()),
                   replaced.end());
    for (const auto &p : replacement_pairs)
        if (p.first < 0 || p.second < 0 ||
            p.first >= TOTAL_GRID_SIZE || p.second >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(p.first, p.second))
            return false;
    const CanonicalRouteGraphCpu &g = route_graph_snapshot != nullptr
        ? *route_graph_snapshot
        : ensure_canonical_route_graph_current_cpu(phase);
    if (net_id >= (int)g.net_to_edges.size())
        return false;
    for (int edge_id : replaced) {
        if (edge_id < 0 || edge_id >= (int)g.edges.size()) return false;
        const CanonicalRouteGraphEdgeCpu &edge = g.edges[edge_id];
        if (!edge.active || edge.net_id != net_id ||
            edge.p0 < 0 || edge.p1 < 0 ||
            edge.p0 >= TOTAL_GRID_SIZE || edge.p1 >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(edge.p0, edge.p1))
            return false;
    }
    unordered_set<unsigned long long> seen;
    seen.reserve(g.net_to_edges[net_id].size() + replacement_pairs.size() + 8);
    for (int edge_id : g.net_to_edges[net_id]) {
        if (binary_search(replaced.begin(), replaced.end(), edge_id))
            continue;
        if (edge_id < 0 || edge_id >= (int)g.edges.size())
            return false;
        const CanonicalRouteGraphEdgeCpu &edge = g.edges[edge_id];
        if (!edge.active) continue;
        if (edge.net_id != net_id || edge.p0 < 0 || edge.p1 < 0 ||
            edge.p0 >= TOTAL_GRID_SIZE || edge.p1 >= TOTAL_GRID_SIZE ||
            !route_pair_geometry_legal_cpu(edge.p0, edge.p1))
            return false;
        unsigned long long key =
            canonical_route_graph_pair_key_cpu(edge.p0, edge.p1);
        if (seen.insert(key).second)
            route_pairs_after.push_back({edge.p0, edge.p1});
    }
    for (const auto &p : replacement_pairs) {
        unsigned long long key =
            canonical_route_graph_pair_key_cpu(p.first, p.second);
        if (seen.insert(key).second)
            route_pairs_after.push_back(p);
    }
    return allow_empty || !route_pairs_after.empty();
}

// Collect one complete canonical net image after removing an exact set of
// graph-edge identities.  This is deliberately distinct from the replacement
// after-image builder: discovery and preparation use it to construct the
// retained old image before any candidate realization exists.  An empty
// retained image is valid when the replacement scope owns the whole net.
static inline bool canonical_route_graph_collect_net_pairs_excluding_edges_cpu(
    int net_id,
    const vector<int> &excluded_edge_ids,
    vector<pair<int, int>> &retained_pairs,
    const CanonicalRouteGraphCpu *route_graph_snapshot = nullptr,
    const char *phase = "canonical_graph_pairs_excluding_edges") {
    static const vector<pair<int, int>> no_replacement_pairs;
    return canonical_route_graph_build_replaced_pairs_after_cpu(
        net_id, excluded_edge_ids, no_replacement_pairs, retained_pairs,
        phase, route_graph_snapshot, true);
}

static inline bool canonical_route_graph_collect_net_complete_pairs_cpu(
    int net_id,
    vector<pair<int, int>> &route_pairs,
    const CanonicalRouteGraphCpu *route_graph_snapshot = nullptr,
    const char *phase = "canonical_graph_complete_net_pairs") {
    static const vector<int> no_replaced_edges;
    return canonical_route_graph_collect_net_pairs_excluding_edges_cpu(
        net_id, no_replaced_edges, route_pairs, route_graph_snapshot, phase);
}

static inline void canonical_output_add_expanded_pair_to_dsu_cpu(
    CanonicalOutputConnectivityDsuCpu &dsu,
    int p0,
    int p1) {
    if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE || p1 >= TOTAL_GRID_SIZE)
        return;
    if (p0 == p1) {
        dsu.add(p0);
        return;
    }
    GridCoord c0 = IDX_decode(p0), c1 = IDX_decode(p1);
    if (c0.l == c1.l) {
        if (c0.x != c1.x && c0.y != c1.y) return;
        int prev = p0;
        dsu.add(prev);
        if (c0.x != c1.x) {
            int step = (c1.x >= c0.x) ? 1 : -1;
            for (int x = c0.x + step; x != c1.x + step; x += step) {
                if (!IDX_in_bounds(c0.l, x, c0.y)) break;
                int cur = IDX(c0.l, x, c0.y);
                dsu.unite_nodes(prev, cur);
                prev = cur;
            }
        } else {
            int step = (c1.y >= c0.y) ? 1 : -1;
            for (int y = c0.y + step; y != c1.y + step; y += step) {
                if (!IDX_in_bounds(c0.l, c0.x, y)) break;
                int cur = IDX(c0.l, c0.x, y);
                dsu.unite_nodes(prev, cur);
                prev = cur;
            }
        }
        return;
    }
    if (c0.x != c1.x || c0.y != c1.y) {
        dsu.unite_nodes(p0, p1);
        return;
    }
    int step = (c1.l >= c0.l) ? 1 : -1;
    int prev = p0;
    dsu.add(prev);
    for (int l = c0.l + step; l != c1.l + step; l += step) {
        if (!IDX_in_bounds(l, c0.x, c0.y)) break;
        int cur = IDX(l, c0.x, c0.y);
        dsu.unite_nodes(prev, cur);
        prev = cur;
    }
}

static inline int canonical_route_graph_validate_route_slot_output_connectivity_cpu(
    const char *phase = "final_output_guard",
    const vector<int> *candidate_db_net_ids = nullptr) {
    if (!three_d_enabled || routes == nullptr || NET_NUM <= 0 ||
        TOTAL_GRID_SIZE <= 0)
        return 0;
    int checked = 0;
    int disconnected = 0;
    int worst_components = 1;
    int samples_printed = 0;
    const int sample_limit = 20;
    auto db_route_to_internal = [] (int node) {
        if (node < 0) return -1;
        auto db_node = layer_index::decode_node(node, X, Y);
        if (db_node.z < 0 || db_node.z >= db::L) return -1;
        int route_l = map_db_layer_to_route_layer(db_node.z);
        if (!IDX_in_bounds(route_l, db_node.x, db_node.y)) return -1;
        return IDX(route_l, db_node.x, db_node.y);
    };
    vector<int> full_scope;
    if (candidate_db_net_ids == nullptr) {
        full_scope.reserve(db::nets.size());
        for (int db_net_id = 0; db_net_id < (int)db::nets.size(); ++db_net_id)
            full_scope.push_back(db_net_id);
        candidate_db_net_ids = &full_scope;
    }
    for (int db_net_id : *candidate_db_net_ids) {
        if (db_net_id < 0 || db_net_id >= (int)db::nets.size()) continue;
        const auto &dbnet = db::nets[db_net_id];
        if (dbnet.subnets.empty() && dbnet.extra_routes.empty()) continue;
        CanonicalOutputConnectivityDsuCpu dsu;
        dsu.id_of.reserve(4096);
        int route_pairs = 0;
        for (int i = 0; i + 1 < (int)dbnet.extra_routes.size(); i += 2) {
            int p0 = db_route_to_internal(dbnet.extra_routes[i]);
            int p1 = db_route_to_internal(dbnet.extra_routes[i + 1]);
            if (p0 < 0 || p1 < 0 || !route_pair_geometry_legal_cpu(p0, p1))
                continue;
            canonical_output_add_expanded_pair_to_dsu_cpu(dsu, p0, p1);
            route_pairs++;
        }
        for (int net_id : dbnet.subnets) {
            if (net_id < 0 || net_id >= NET_NUM) continue;
            int pin_begin = pin_cnt_sum_cpu[net_id];
            int pin_end = pin_cnt_sum_cpu[net_id + 1];
            int pin_cnt = pin_end - pin_begin;
            if (pin_cnt <= 0) continue;
            int *net_routes = routes + pin_begin * ROUTE_PER_PIN;
            int hi = clamp_route_head_cpu(net_routes, pin_cnt);
            for (int slot = 1; slot + 1 < hi; slot += 2) {
                int p0 = net_routes[slot];
                int p1 = net_routes[slot + 1];
                if (p0 < 0 || p1 < 0 ||
                    p0 >= TOTAL_GRID_SIZE || p1 >= TOTAL_GRID_SIZE ||
                    !route_pair_geometry_legal_cpu(p0, p1))
                    continue;
                canonical_output_add_expanded_pair_to_dsu_cpu(dsu, p0, p1);
                route_pairs++;
            }
        }
        if (dsu.id_of.empty()) continue;
        checked++;
        unordered_set<int> roots;
        roots.reserve(dsu.parent.size());
        for (int id = 0; id < (int)dsu.parent.size(); ++id) {
            int root = dsu.find_id(id);
            if (root >= 0) roots.insert(root);
        }
        int components = max(1, (int)roots.size());
        if (components <= 1) continue;
        disconnected++;
        worst_components = max(worst_components, components);
        if (samples_printed < sample_limit) {
            printf("    [canonical-route-slot-output-guard-sample] phase=%s db_net=%d name=%s components=%d subnets=%zu route_pairs=%d nodes=%zu\n",
                   phase != nullptr ? phase : "unknown", db_net_id,
                   dbnet.name.c_str(), components, dbnet.subnets.size(),
                   route_pairs, dsu.id_of.size());
            // Which component holds each pin's access points and stub ends.
            map<int, int> component_size;
            map<int, int> component_sample;
            for (int id = 0; id < (int)dsu.parent.size(); ++id) {
                const int root = dsu.find_id(id);
                component_size[root]++;
                component_sample.emplace(root, dsu.node_of[id]);
            }
            for (const auto &entry : component_size) {
                const GridCoord c = IDX_decode(component_sample[entry.first]);
                printf("      [route-slot-guard-component] root=%d nodes=%d sample=(l=%d,x=%d,y=%d)\n",
                       entry.first, entry.second, c.l, c.x, c.y);
            }
            for (int k = 0; k < (int)dbnet.pin_access_groups.size(); ++k) {
                std::string where;
                for (int encoded : dbnet.pin_access_groups[k]) {
                    const int node = db_route_to_internal(encoded);
                    const auto it = dsu.id_of.find(node);
                    where += it == dsu.id_of.end()
                                 ? std::string("-")
                                 : std::to_string(dsu.find_id(it->second));
                    where += ',';
                }
                const int committed = k < (int)dbnet.committed_pin_access.size()
                                          ? dbnet.committed_pin_access[k] : -1;
                const auto cit = dsu.id_of.find(db_route_to_internal(committed));
                printf("      [route-slot-guard-pin] pin=%d access_components=[%s] committed_component=%d\n",
                       k, where.c_str(),
                       cit == dsu.id_of.end() ? -1 : dsu.find_id(cit->second));
            }
            for (int i = 0; i + 1 < (int)dbnet.extra_routes.size(); i += 2) {
                const auto it = dsu.id_of.find(db_route_to_internal(dbnet.extra_routes[i]));
                printf("      [route-slot-guard-stub] stub=%d component=%d\n", i / 2,
                       it == dsu.id_of.end() ? -1 : dsu.find_id(it->second));
            }
            fflush(stdout);
            samples_printed++;
        }
    }
    if (LOG || disconnected > 0) {
        printf("    [canonical-route-slot-output-guard] phase=%s scope=%s checked=%d disconnected=%d worst_components=%d\n",
               phase != nullptr ? phase : "unknown",
               candidate_db_net_ids == &full_scope ? "all" : "touched",
               checked, disconnected, worst_components);
        fflush(stdout);
    }
    return disconnected;
}

static inline int canonical_route_graph_validate_final_output_cpu(
    const char *phase = "final_output_guard",
    const vector<int> *candidate_net_ids = nullptr) {
    const auto &g = ensure_canonical_route_graph_current_cpu(phase);
    int stale_refs = 0;
    int illegal_geometry = 0;
    int illegal_paired_hbt = 0;
    vector<int> full_scope;
    if (candidate_net_ids == nullptr) {
        full_scope.reserve(g.net_to_edges.size());
        for (int net_id = 0; net_id < (int)g.net_to_edges.size(); ++net_id)
            full_scope.push_back(net_id);
        candidate_net_ids = &full_scope;
    }
    for (int net_id : *candidate_net_ids) {
        if (net_id < 0 || net_id >= (int)g.net_to_edges.size()) {
            stale_refs++;
            continue;
        }
        for (int edge_id : g.net_to_edges[net_id]) {
            if (edge_id < 0 || edge_id >= (int)g.edges.size() ||
                !g.edges[edge_id].active) {
                stale_refs++;
                continue;
            }
            const CanonicalRouteGraphEdgeCpu &edge = g.edges[edge_id];
            if (edge.p0 < 0 || edge.p1 < 0 ||
                edge.p0 >= TOTAL_GRID_SIZE || edge.p1 >= TOTAL_GRID_SIZE ||
                !route_pair_geometry_legal_cpu(edge.p0, edge.p1)) {
                illegal_geometry++;
                continue;
            }
            vector<int> pair_path = {edge.p0, edge.p1};
            if (!path_respects_paired_hbt_assignment_cpu(edge.net_id, pair_path))
                illegal_paired_hbt++;
        }
    }
    int issues = stale_refs + illegal_geometry + illegal_paired_hbt;
    if (LOG || issues > 0) {
        printf("    [canonical-route-graph-guard] phase=%s scope=%s active=%d stale_refs=%d illegal_geometry=%d illegal_paired_hbt=%d epoch=%lld\n",
               phase != nullptr ? phase : "unknown",
               candidate_net_ids == &full_scope ? "all" : "touched",
               g.initialized ? 1 : 0, stale_refs, illegal_geometry,
               illegal_paired_hbt, g.epoch);
        fflush(stdout);
    }
    return issues;
}

#endif  // F3DGR_DATABASE_CANONICAL_ROUTE_GRAPH_RUNTIME_PART
