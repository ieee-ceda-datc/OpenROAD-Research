#pragma once

#include <memory>
#include <stdexcept>
#include <vector>
#include "fast_timer.hpp"

namespace f3dgr::timing {
// One frozen routing epoch owns this pool. Each worker exclusively owns its
// slot; all trials roll back, and neither the source graph nor its calibration
// may change until the pool is destroyed. Lazy copies avoid unused workspaces.
class FrozenTimingTrials {
    const FastTimer& source_;
    std::vector<std::unique_ptr<FastTimer>> workers_;
public:
    FrozenTimingTrials(const FastTimer& source,int workers)
        :source_(source),workers_(std::max(1,workers)) {}
    FastTimer& worker(int index) {
        if(index<0 || index>=int(workers_.size()))
            throw std::out_of_range("frozen timing worker index");
        auto& timer=workers_[index];
        if(!timer) timer=std::make_unique<FastTimer>(source_);
        return *timer;
    }
    int instantiated() const {
        int count=0;for(const auto& timer:workers_) count+=bool(timer);
        return count;
    }
};
} // namespace f3dgr::timing
