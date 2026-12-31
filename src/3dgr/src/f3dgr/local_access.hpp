#pragma once

#include <algorithm>
#include <stdexcept>
#include <vector>
#include "integration.hpp"

namespace f3dgr::embedded {

// Like grt::Net::isLocal, compare selected on-grid XY, not raw pin shapes
// or projected route layers. The DB keeps one min/max interval per XY.
// Split it into adjacent physical steps for the typed solution and RC.
inline bool buildLocalViaStack(const Net& net, const std::vector<int>& layer_to_die,
                               int area, const std::vector<int>& selected,
                               std::vector<int>& extra) {
    if (net.input_is_presplit || net.input_die < 0 || area <= 0 ||
        selected.size() < 2 || selected.size() != net.terminals.size() ||
        std::any_of(net.terminals.begin(), net.terminals.end(),
                    [](const Terminal& pin) { return pin.is_hbt_boundary; }))
        return false;
    const auto [lo, hi] = std::minmax_element(selected.begin(), selected.end());
    if (*lo < 0 || *lo == *hi || *hi / area >= int(layer_to_die.size())) return false;
    for (int ap : selected)
        if (ap % area != *lo % area) return false;
    for (int z = *lo / area; z <= *hi / area; ++z)
        if (layer_to_die[z] != net.input_die) return false;
    if (extra.size() != 2 || extra.front() != *lo || extra.back() != *hi)
        throw std::logic_error("Inconsistent local access interval on " + net.name);
    if (*hi - *lo > area) {
        extra.clear();
        for (int ap = *lo; ap < *hi; ap += area) {
            extra.push_back(ap);
            extra.push_back(ap + area);
        }
    }
    return true;
}

}  // namespace f3dgr::embedded
