#pragma once

namespace f3dgr::contest {

// The typed OpenROAD handoff exports either the original same-die net or
// exactly SN0-HBT-SN1-HBT-SN2. Input boundary nets retain their existing HBT
// identities and cannot be split a second time by the movable route graph.
inline constexpr bool movableHbtCountAllowed(bool input_is_presplit,
                                             int movable_hbt_count) {
    return movable_hbt_count == 0 ||
           (!input_is_presplit && movable_hbt_count == 2);
}

}  // namespace f3dgr::contest
