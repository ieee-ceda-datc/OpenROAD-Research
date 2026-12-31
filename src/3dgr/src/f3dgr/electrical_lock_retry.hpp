#pragma once
#include <vector>

namespace f3dgr::electrical_lock_retry {
// Call only after publishing fresh electrical inputs, outside parallel search.
// A failure belongs to the old model epoch. Recheck only previously locked
// units; a valid current incumbent permits ordinary total-J search again.
// The callback bypasses the old lock but must perform the normal full score.
// Stage results before publication so an exception changes no lock state.
template<class Evaluate>
std::vector<int> recover(std::vector<char>& locked, Evaluate&& evaluate) {
    std::vector<int> recovered;
    for(int unit=0;unit<int(locked.size());++unit)
        if(locked[unit] && evaluate(unit)) recovered.push_back(unit);
    for(int unit:recovered) locked[unit]=0;
    return recovered;
}
}
