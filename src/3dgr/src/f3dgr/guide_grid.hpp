#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>

namespace f3dgr::guide_post {
// GuideProcessor/frBlock's coordinate contract: count denotes cells, and the
// first/last cell extends to the die boundary. The final partial strip is not
// an extra cell. Point access on an interior boundary belongs to both cells.
struct GuideGridAxis {
    int origin, pitch, count, die_min, die_max;
    void validate() const {
        if (pitch <= 0 || count <= 0 || die_min >= die_max)
            throw std::invalid_argument("invalid native guide grid axis");
    }
    int index(int coordinate) const {
        return int(std::clamp((int64_t(coordinate) - origin) / pitch,
                              int64_t(0), int64_t(count - 1)));
    }
    // {first,last}, inclusive; at most two adjacent indices.
    std::array<int,2> pointCells(int coordinate) const {
        const int64_t offset = std::clamp(int64_t(coordinate) - origin,
                                         int64_t(0), int64_t(pitch)*count-1);
        const int base = int(offset / pitch);
        return {base - (base > 0 && offset % pitch == 0), base};
    }
    int lower(int cell) const { return cell == 0 ? die_min : origin + cell*pitch; }
    int upper(int cell) const { return cell == count-1 ? die_max : origin + (cell+1)*pitch; }
};
} // namespace f3dgr::guide_post
