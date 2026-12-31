#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace f3dgr::canonical_lookup {

// Lookup-only index: iteration order never determines canonical node/edge IDs.
// IDs still come from the caller's first occurrence in the original tree walk.
// Keep a bounded table per thread, sized by visited candidates rather than by
// the chip grid. An oversized or nested call gets private temporary storage.
template <class Key, class Hash>
class Index {
    struct Slot {
        Key key{};
        int value = -1;
        std::uint32_t generation = 0;
    };
    struct Storage {
        std::vector<Slot> slots;
        std::uint32_t generation = 0;
        bool borrowed = false;
    };
    inline static thread_local Storage retained_;
    static constexpr std::size_t retained_slots = 1U << 16;
    std::unordered_map<Key, int, Hash> legacy_;
    Storage temporary_;
    Storage* storage_ = nullptr;

    static std::size_t capacityFor(std::size_t count) {
        if (count > std::numeric_limits<std::size_t>::max() / 2)
            throw std::length_error("canonical lookup size overflow");
        std::size_t capacity = 8;
        const auto needed = count * 2;
        while (capacity < needed) {
            if (capacity > std::numeric_limits<std::size_t>::max() / 2)
                throw std::length_error("canonical lookup capacity overflow");
            capacity *= 2;
        }
        return capacity;
    }
    std::size_t slotFor(const Key& key) const {
        // The existing coordinate hash packs y into its low bits. Mix before
        // masking a power-of-two table, so rows/columns do not form long runs.
        std::uint64_t hash = Hash{}(key);
        hash ^= hash >> 30;
        hash *= UINT64_C(0xbf58476d1ce4e5b9);
        hash ^= hash >> 27;
        hash *= UINT64_C(0x94d049bb133111eb);
        hash ^= hash >> 31;
        const auto mask = storage_->slots.size() - 1;
        std::size_t slot = static_cast<std::size_t>(hash) & mask;
        while (storage_->slots[slot].generation == storage_->generation &&
               !(storage_->slots[slot].key == key))
            slot = (slot + 1) & mask;
        return slot;
    }
public:
    explicit Index(std::size_t maximum_entries, bool flat) {
        if (!flat) {
            legacy_.reserve(maximum_entries);
            return;
        }
        const auto capacity = capacityFor(maximum_entries);
        Storage* storage = !retained_.borrowed && capacity <= retained_slots
                               ? &retained_ : &temporary_;
        if (storage->slots.size() < capacity) storage->slots.resize(capacity);
        if (++storage->generation == 0) {
            for (auto& slot : storage->slots) slot.generation = 0;
            storage->generation = 1;
        }
        storage->borrowed = true;
        storage_ = storage;
    }
    Index(const Index&) = delete;
    Index& operator=(const Index&) = delete;
    ~Index() { if (storage_) storage_->borrowed = false; }

    int find(const Key& key) const {
        if (!storage_) {
            const auto found = legacy_.find(key);
            return found == legacy_.end() ? -1 : found->second;
        }
        const auto& slot = storage_->slots[slotFor(key)];
        return slot.generation == storage_->generation ? slot.value : -1;
    }
    void emplace(const Key& key, int value) {
        if (!storage_) {
            legacy_.emplace(key, value);
            return;
        }
        auto& slot = storage_->slots[slotFor(key)];
        if (slot.generation == storage_->generation) return;
        slot.key = key;
        slot.value = value;
        slot.generation = storage_->generation;
    }
};
} // namespace f3dgr::canonical_lookup
