#pragma once
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace f3dgr {
// One immutable external-state query scope. Construct after propagation and
// destroy before any graph/constraint/parasitic/library mutation. Keys are
// exact dense identities, not hashes; values become visible only on success.
template<class Value> class SnapshotQueryCache {
    std::vector<Value> values_;
    std::vector<unsigned char> valid_;
    std::size_t hits_ = 0, misses_ = 0;
public:
    explicit SnapshotQueryCache(std::size_t size) : values_(size), valid_(size, 0) {}
    template<class Query>
    Value get(std::size_t key, Query&& query) {
        if (key >= values_.size()) throw std::out_of_range("snapshot query key");
        if (valid_[key]) { ++hits_; return values_[key]; }
        Value value = query();
        values_[key] = value;
        valid_[key] = 1;
        ++misses_;
        return value;
    }
    std::size_t hits() const { return hits_; }
    std::size_t misses() const { return misses_; }
};
} // namespace f3dgr
