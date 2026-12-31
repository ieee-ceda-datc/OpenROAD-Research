#pragma once

#include <cstdlib>
#include <cstring>
#include <initializer_list>

namespace f3dgr::routing_flow {

// One complete development flow. Individual legacy experiment switches remain
// available to replay their recorded configurations.
inline bool timing3d() {
    const char* flow = std::getenv("MYGR_FLOW");
    return flow != nullptr && std::strcmp(flow, "timing3d") == 0;
}

// Env-or-flow gate shared by every Ceff switch reader: if any key in `all` is
// set, the env decides (on iff some key in `on` is nonzero; explicit 0 = off);
// when none is set, follow the flow (on under timing3d).
inline bool envOrFlow(std::initializer_list<const char*> all,
                      std::initializer_list<const char*> on) {
    bool any_set = false;
    for (const char* k : all) any_set = any_set || std::getenv(k) != nullptr;
    if (!any_set) return timing3d();
    for (const char* k : on) {
        const char* e = std::getenv(k);
        if (e != nullptr && std::atoi(e) != 0) return true;
    }
    return false;
}

// Reference timing is a dependency of remaining optimization/diagnostics,
// not of physical route validation or serialization. Legacy flows retain
// their checkpoint behavior; an unknown physical schedule cannot defer.
struct PostRouteTimingPolicy {
    bool mainline = false;
    int physical_maze_rounds = -1;
    bool guide_refinement = false;
    bool diagnostics = false;
    bool external_hook = false;
    bool route_repair = false;

    bool deferReference() const {
        return mainline && physical_maze_rounds == 0 && !guide_refinement &&
               !diagnostics && !external_hook && !route_repair;
    }
};

}  // namespace f3dgr::routing_flow
