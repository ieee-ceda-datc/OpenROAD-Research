#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace f3dgr::maze_planar {

struct Window {
    int x0, y0, width, height;

    std::size_t index(int x, int y) const noexcept {
        return std::size_t(x - x0) * std::size_t(height) +
               std::size_t(y - y0);
    }
};

// Targets lie inside the search window. Positive separable edge lengths make
// its distance transform equal to the full-chip transform at every searched
// point. Keep the original arithmetic order to preserve A* tie breaking.
inline void buildLowerBounds(
    const Window& window, const std::vector<std::array<int, 3>>& targets,
    const std::vector<double>& x_prefix, const std::vector<double>& y_prefix,
    double infinity, std::vector<double>& bounds) {
    const int x1 = window.x0 + window.width;
    const int y1 = window.y0 + window.height;
    bounds.assign(std::size_t(window.width) * std::size_t(window.height), infinity);
    for (const auto& target : targets)
        bounds[window.index(target[1], target[2])] = 0.0;
    for (int y = window.y0; y < y1; ++y) {
        for (int x = window.x0 + 1; x < x1; ++x) {
            const double previous = bounds[window.index(x - 1, y)];
            if (previous < infinity)
                bounds[window.index(x, y)] = std::min(
                    bounds[window.index(x, y)],
                    previous + x_prefix[x] - x_prefix[x - 1]);
        }
        for (int x = x1 - 2; x >= window.x0; --x) {
            const double previous = bounds[window.index(x + 1, y)];
            if (previous < infinity)
                bounds[window.index(x, y)] = std::min(
                    bounds[window.index(x, y)],
                    previous + x_prefix[x + 1] - x_prefix[x]);
        }
    }
    for (int x = window.x0; x < x1; ++x) {
        for (int y = window.y0 + 1; y < y1; ++y) {
            const double previous = bounds[window.index(x, y - 1)];
            if (previous < infinity)
                bounds[window.index(x, y)] = std::min(
                    bounds[window.index(x, y)],
                    previous + y_prefix[y] - y_prefix[y - 1]);
        }
        for (int y = y1 - 2; y >= window.y0; --y) {
            const double previous = bounds[window.index(x, y + 1)];
            if (previous < infinity)
                bounds[window.index(x, y)] = std::min(
                    bounds[window.index(x, y)],
                    previous + y_prefix[y + 1] - y_prefix[y]);
        }
    }
}

} // namespace f3dgr::maze_planar
