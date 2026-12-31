#pragma once

#include <limits>
#include <stdexcept>
#include <type_traits>

namespace f3dgr::rsmt {

// Journal needs only .events, whose values have a signed integral .delta.
// The concrete overlay kinds and merge operation remain owned by the caller.
// No events are coalesced or clamped: a CA replacement can legitimately take
// an overlay entry below zero because its immutable snapshot is separate.
// Merge the returned journal with no capture active, exactly once, to release
// an adopted journal. Replaying the adopted journal restores a rejected unit.
// For a multi-side unit, prepare all inverses before mutating any overlay.
template <class Journal>
[[nodiscard]] Journal inverseOverlayJournal(const Journal& journal) {
    Journal inverse;
    inverse.events.reserve(journal.events.size());
    for (auto it = journal.events.rbegin(); it != journal.events.rend(); ++it) {
        auto event = *it;
        using Delta = std::remove_cv_t<decltype(event.delta)>;
        static_assert(std::is_integral_v<Delta> && std::is_signed_v<Delta>,
                      "RSMT overlay deltas must be signed integers");
        if (event.delta == std::numeric_limits<Delta>::min())
            throw std::overflow_error("RSMT overlay delta inverse is not representable");
        event.delta = -event.delta;
        inverse.events.push_back(event);
    }
    return inverse;
}

}  // namespace f3dgr::rsmt
