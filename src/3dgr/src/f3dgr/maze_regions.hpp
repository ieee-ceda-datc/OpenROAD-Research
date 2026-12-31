#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace f3dgr::maze_regions {

struct Box {
    int x0 = 0, y0 = 0, x1 = 0, y1 = 0; // Half-open GCell coordinates.

    bool contains(int x, int y) const noexcept {
        return x >= x0 && x < x1 && y >= y0 && y < y1;
    }
    bool contains(const Box& other) const noexcept {
        return other.x0 >= x0 && other.y0 >= y0 &&
               other.x1 <= x1 && other.y1 <= y1;
    }
};

struct AxisSegment { int x0, y0, x1, y1; };

// Both endpoints of every mutable edge lie in the core. The caller retains
// the prefix and suffix, including the boundary connection, verbatim.
inline bool clipAxisSegment(const Box& box, AxisSegment& segment) {
    if (segment.y0 == segment.y1 && segment.x0 != segment.x1) {
        if (segment.y0 < box.y0 || segment.y0 >= box.y1) return false;
        const bool forward = segment.x0 < segment.x1;
        const int lo = std::max(std::min(segment.x0, segment.x1), box.x0);
        const int hi = std::min(std::max(segment.x0, segment.x1), box.x1 - 1);
        if (lo >= hi) return false;
        segment.x0 = forward ? lo : hi;
        segment.x1 = forward ? hi : lo;
        return true;
    }
    if (segment.x0 == segment.x1 && segment.y0 != segment.y1) {
        if (segment.x0 < box.x0 || segment.x0 >= box.x1) return false;
        const bool forward = segment.y0 < segment.y1;
        const int lo = std::max(std::min(segment.y0, segment.y1), box.y0);
        const int hi = std::min(std::max(segment.y0, segment.y1), box.y1 - 1);
        if (lo >= hi) return false;
        segment.y0 = forward ? lo : hi;
        segment.y1 = forward ? hi : lo;
        return true;
    }
    return false;
}

// Shift the partition between rounds so a fixed boundary never owns the
// same hotspot in every round. Every GCell still belongs to exactly one core.
class Partition {
public:
    Partition(int width, int height, int side, int round)
        : width_(width), height_(height), side_(side) {
        if (width <= 0 || height <= 0 || side <= 0)
            throw std::invalid_argument("invalid Maze region dimensions");
        const int phase = ((round - 1) % 3 + 3) % 3;
        shift_ = phase * side / 3;
        columns_ = (width + shift_ + side - 1) / side;
        rows_ = (height + shift_ + side - 1) / side;
    }

    int owner(int x, int y) const {
        if (x < 0 || y < 0 || x >= width_ || y >= height_)
            throw std::out_of_range("Maze region point outside the chip");
        return ((x + shift_) / side_) * rows_ + (y + shift_) / side_;
    }

    Box core(int id) const {
        if (id < 0 || id >= columns_ * rows_)
            throw std::out_of_range("invalid Maze region id");
        const int x = (id / rows_) * side_ - shift_;
        const int y = (id % rows_) * side_ - shift_;
        return {std::max(0, x), std::max(0, y),
                std::min(width_, x + side_), std::min(height_, y + side_)};
    }

    int count() const noexcept { return columns_ * rows_; }

private:
    int width_, height_, side_, shift_ = 0, columns_ = 0, rows_ = 0;
};

struct Job {
    std::size_t index = 0;
    int original_net = -1;
    int x = 0, y = 0;
};

struct Work {
    int region = -1;
    Box core;
    std::vector<std::size_t> jobs;
};

// All alternatives of an original net stay with one worker. This also
// protects shared route slots when several input subnets belong to that net.
inline std::vector<Work> makeWork(const Partition& partition,
                                  const std::vector<Job>& jobs) {
    std::map<int, int> net_owner;
    std::map<int, Work> work;
    for (const Job& job : jobs) {
        if (job.original_net < 0)
            throw std::invalid_argument("Maze region job has no original net");
        const int proposed_owner = partition.owner(job.x, job.y);
        const auto entry = net_owner.emplace(job.original_net, proposed_owner);
        const int owner = entry.first->second;
        auto& region = work[owner];
        region.region = owner;
        region.core = partition.core(owner);
        region.jobs.push_back(job.index);
    }
    std::vector<Work> result;
    result.reserve(work.size());
    for (auto& entry : work) result.push_back(std::move(entry.second));
    // Longer queues enter the pool first. Ties retain region order; results
    // are stored by job index, never by the order workers finish.
    std::stable_sort(result.begin(), result.end(),
                     [](const Work& a, const Work& b) {
                         return a.jobs.size() > b.jobs.size();
                     });
    return result;
}

// One worker's congestion map. The immutable input is copied once per wave;
// undoing a region touches only resources changed by that region. Other
// workers never observe these writes before the publication barrier.
class Demand {
public:
    void beginWave(const std::vector<float>& snapshot) {
        values_ = snapshot;
        saved_.clear();
    }

    bool canApply(const std::vector<std::pair<int, double>>& deltas) const {
        std::map<int, double> merged;
        for (const auto& delta : deltas) {
            if (delta.first < 0 ||
                static_cast<std::size_t>(delta.first) >= values_.size() ||
                !std::isfinite(delta.second)) return false;
            merged[delta.first] += delta.second;
        }
        for (const auto& delta : merged) {
            const double after = values_[delta.first] + delta.second;
            if (!std::isfinite(after) || after < -1.0e-5) return false;
        }
        return true;
    }

    bool apply(const std::vector<std::pair<int, double>>& deltas) {
        if (!canApply(deltas)) return false;
        std::map<int, double> merged;
        for (const auto& delta : deltas) merged[delta.first] += delta.second;
        for (const auto& delta : merged) {
            saved_.emplace(delta.first, values_[delta.first]);
            values_[delta.first] = static_cast<float>(
                std::max(0.0, values_[delta.first] + delta.second));
        }
        return true;
    }

    void endRegion() noexcept {
        for (const auto& saved : saved_) values_[saved.first] = saved.second;
        saved_.clear();
    }

    const std::vector<float>& values() const noexcept { return values_; }

private:
    std::vector<float> values_;
    std::map<int, float> saved_;
};

} // namespace f3dgr::maze_regions
