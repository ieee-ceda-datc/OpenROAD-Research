#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace f3dgr::timing {

// A bounded integer priority queue. Each upper bit represents one nonempty
// word below it. The ordering is exactly that of an integer min/max heap;
// storage is retained between fully drained propagation passes.
class TopologicalBitQueue {
    std::vector<std::vector<std::uint64_t>> levels_;
    std::size_t domain_ = 0;
    mutable std::size_t top_ = 0;
    mutable bool top_valid_ = false;
    bool reverse_ = false;
public:
    void reset(std::size_t domain, bool reverse) {
        reverse_ = reverse;
        top_valid_ = false;
        if (domain_ == domain && empty()) return;
        if (!domain) { levels_.clear(); domain_ = 0; return; }
        // Allocation failure must leave a complete old hierarchy: otherwise
        // a subsequent same-domain reset could mistake partial storage for
        // a fully drained queue.
        std::vector<std::vector<std::uint64_t>> replacement;
        for (std::size_t count = domain;;) {
            const std::size_t words = (count + 63) / 64;
            replacement.emplace_back(words, 0);
            if (words == 1) break;
            count = words;
        }
        levels_.swap(replacement);
        domain_ = domain;
    }
    bool empty() const { return levels_.empty() || !levels_.back()[0]; }
    void push(int value) {
        std::size_t index = static_cast<std::size_t>(value);
        // All clients supply a valid topological index, just as for their
        // adjacency arrays. Do not turn an invalid vertex into a valid one.
        top_valid_ = false;
        for (auto& level : levels_) {
            auto& word = level[index >> 6];
            const auto old = word;
            word |= std::uint64_t(1) << (index & 63);
            if (old) break;
            index >>= 6;
        }
    }
    int top() const {
        if (!top_valid_) {
            std::size_t index = 0;
            for (std::size_t level = levels_.size(); level-- > 0;) {
                const auto word = levels_[level][index];
                const unsigned bit = reverse_ ? 63U - __builtin_clzll(word)
                                              : __builtin_ctzll(word);
                index = (index << 6) + bit;
            }
            top_ = index;
            top_valid_ = true;
        }
        return static_cast<int>(top_);
    }
    void pop() {
        std::size_t index = static_cast<std::size_t>(top());
        top_valid_ = false;
        for (auto& level : levels_) {
            auto& word = level[index >> 6];
            word &= ~(std::uint64_t(1) << (index & 63));
            if (word) break;
            index >>= 6;
        }
    }
};

} // namespace f3dgr::timing
