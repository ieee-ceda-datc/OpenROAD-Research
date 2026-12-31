#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <string>

namespace f3dgr::guide {
inline bool sharedBranchGroupEnabled() {
    const char* value = std::getenv("MYGR_SHARED_BRANCH_GROUP");
    return value && std::atoi(value) != 0;
}
// Collected while the existing guide plan visits real terminals. The producer
// supplies actual finite STA endpoint status; a large reset name alone is not
// sufficient (an unconstrained reset must stay on the ordinary path).
struct CandidateFeatures {
    std::size_t loads = 0;
    std::size_t constrained_recovery = 0;
    double endpoint_weight = 0;
    double max_branch_weight = 0;
    std::array<double,4> branch_group{};
    bool collect_branch_group = false;

    explicit CandidateFeatures(bool distributed_branches = false)
        : collect_branch_group(distributed_branches) {}

    void addWeight(double weight) {
        if (!std::isfinite(weight) || weight <= 0) return;
        endpoint_weight += weight;
        max_branch_weight = std::max(max_branch_weight, weight);
        // A differentiable endpoint gradient can divide across several
        // equally critical branches. Retain a small influential group during
        // the existing terminal scan; no extra timing propagation or sort.
        if (collect_branch_group)
            for (double& branch : branch_group)
                if (weight > branch) std::swap(weight, branch);
    }
    double branchGroupWeight() const {
        return branch_group[0]+branch_group[1]+branch_group[2]+branch_group[3];
    }

    void add(const std::string& name, bool is_driver,
             bool constrained_endpoint, double weight = 0) {
        if (is_driver) return;
        ++loads;
        addWeight(weight);
        const auto tail = name.substr(name.rfind('/') + 1);
        if (constrained_endpoint && (tail == "RN" || tail == "SN"))
            ++constrained_recovery;
    }
    bool recoveryTrunk() const {
        return constrained_recovery >= 4096 && 2 * constrained_recovery > loads;
    }
    // Reverse endpoint derivatives already count the downstream influence of
    // each branch. Select a shared data bottleneck, not fanout alone. The size
    // domain is the existing ordinary guide-repair domain.
    bool sharedData() const {
        return loads >= 100 && loads < 4096 && 2 * constrained_recovery <= loads &&
            endpoint_weight >= 2 * loads &&
            (max_branch_weight >= loads ||
             (collect_branch_group && branchGroupWeight() >= loads));
    }
};
} // namespace f3dgr::guide
