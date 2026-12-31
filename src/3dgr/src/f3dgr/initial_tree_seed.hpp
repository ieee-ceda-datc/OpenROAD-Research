#pragma once
#include <atomic>
#include <map>
#include <vector>

namespace f3dgr::td {
// Immutable during parallel RSMT construction. Each graph uses the existing
// topology convention: adjacency followed by the encoded XY positions.
inline std::map<int, std::vector<std::vector<int>>>& initialTreeSeeds() {
    static std::map<int, std::vector<std::vector<int>>> seeds;
    return seeds;
}
inline std::atomic<std::size_t>& initialTreeSeedUses() {
    static std::atomic<std::size_t> uses{0};
    return uses;
}
}  // namespace f3dgr::td
