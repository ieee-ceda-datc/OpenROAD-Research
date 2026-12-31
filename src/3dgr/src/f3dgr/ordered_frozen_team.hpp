#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace f3dgr {

struct OrderedFrozenTeamStats {
    std::uint64_t waves=0,parallel_regions=0;
    int workers=1;
    bool persistent=false;
};

// prepare(count) and publish() run on the caller's thread. Each successful
// prepare freezes one read image until all indexed jobs have joined. No next
// wave is prepared before the previous wave's ordered publication completes.
// A zero-job wave is meaningful (e.g. an already validated speculative batch).
// Work exceptions are rethrown in slot order, before publishing that wave.
// No exception may escape an OpenMP region; all workers leave it together.
template<class Prepare,class Work,class Publish>
OrderedFrozenTeamStats runOrderedFrozenTeam(int threads,bool persistent,
        Prepare&& prepare,Work&& work,Publish&& publish) {
    OrderedFrozenTeamStats stats;
#ifdef _OPENMP
    if(omp_in_parallel()) threads=1;
#else
    threads=1;
#endif
    threads=std::max(1,threads);
    std::size_t count=0;
    std::vector<std::exception_ptr> failures;
    auto next=[&] {
        if(!prepare(count)) return false;
        failures.assign(count,{});
        return true;
    };
    auto generate=[&](std::size_t index) {
        try {work(index);} catch(...) {failures[index]=std::current_exception();}
    };
    auto commit=[&] {
        for(const auto& failure:failures) if(failure) std::rethrow_exception(failure);
        publish();++stats.waves;
    };
    bool ready=next();
    if(!ready) return stats;
#ifdef _OPENMP
    if(persistent && threads>1) {
        stats.persistent=true;stats.parallel_regions=1;
        std::exception_ptr failure;
        #pragma omp parallel num_threads(threads)
        {
            #pragma omp master
            stats.workers=omp_get_num_threads();
            while(ready) {
                #pragma omp for schedule(dynamic,1)
                for(std::size_t index=0;index<count;++index) generate(index);
                // The worksharing barrier makes every slot visible. The
                // final barrier publishes both the new ledger and next jobs.
                #pragma omp master
                {
                    try {commit();ready=next();}
                    catch(...) {failure=std::current_exception();ready=false;}
                }
                #pragma omp barrier
            }
        }
        if(failure) std::rethrow_exception(failure);
        return stats;
    }
#else
    (void)persistent;
#endif
    do {
#ifdef _OPENMP
        if(threads>1 && count>1) {
            ++stats.parallel_regions;
            #pragma omp parallel num_threads(threads)
            {
                #pragma omp master
                stats.workers=omp_get_num_threads();
                #pragma omp for schedule(dynamic,1)
                for(std::size_t index=0;index<count;++index) generate(index);
            }
        } else
#endif
        {for(std::size_t index=0;index<count;++index) generate(index);}
        commit();ready=next();
    } while(ready);
    return stats;
}

} // namespace f3dgr
