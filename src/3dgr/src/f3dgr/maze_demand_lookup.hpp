#pragma once

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace f3dgr::maze_search {

// Search-local index of an already coalesced signed resource overlay. Slots
// are reused between searches; generation tags isolate every immutable view.
class DeltaLookup {
public:
    void build(const std::vector<std::pair<int, double>>& deltas) {
        if (++generation_ == 0) {
            for (auto& slot : slots_) slot.generation = 0;
            generation_ = 1;
        }
        std::size_t capacity = 8;
        while (capacity / 2 < deltas.size()) capacity *= 2;
        if (slots_.size() < capacity) slots_.resize(capacity);
        mask_ = slots_.size() - 1;
        for (const auto& delta : deltas) {
            if (delta.first < 0) continue;
            std::size_t index = hash(delta.first) & mask_;
            while (slots_[index].generation == generation_ &&
                   slots_[index].key != delta.first)
                index = (index + 1) & mask_;
            slots_[index] = {delta.first, generation_, delta.second};
        }
    }

    double adjustment(int key) const noexcept {
        if (key < 0 || slots_.empty()) return 0.0;
        std::size_t index = hash(key) & mask_;
        while (slots_[index].generation == generation_) {
            if (slots_[index].key == key) return slots_[index].value;
            index = (index + 1) & mask_;
        }
        return 0.0;
    }

private:
    static std::uint32_t hash(int key) noexcept {
        std::uint32_t value = static_cast<std::uint32_t>(key);
        value ^= value >> 16;
        value *= 0x7feb352du;
        value ^= value >> 15;
        value *= 0x846ca68bu;
        return value ^ (value >> 16);
    }

    struct Slot { int key = 0; std::uint32_t generation = 0; double value = 0.0; };
    std::vector<Slot> slots_;
    std::size_t mask_ = 0;
    std::uint32_t generation_ = 0;
};

} // namespace f3dgr::maze_search
