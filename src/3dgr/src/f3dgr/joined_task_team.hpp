#pragma once
#include <algorithm>
#include <cstddef>
#include <exception>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace f3dgr {
// The calling thread controls a sequence of differently shaped batches.
// Every forEach joins before returning, so the next serial publication sees
// all results and no worker sees a partially updated resource image. Unlike
// an unconstrained thread pool, this uses one existing OpenMP team and keeps
// OpenMP worker identities / thread-local construction workspaces intact.
class JoinedTaskTeam {
    bool active_ = false;
    int workers_ = 1;
public:
    int workers() const { return workers_; }
    template<class Controller>
    void run(int threads, Controller&& control) {
        threads=std::max(threads,1);
#ifdef _OPENMP
        if(threads>1 && !omp_in_parallel()) {
            std::exception_ptr failure;
#pragma omp parallel num_threads(threads)
            {
#pragma omp master
                {
                    active_=true;workers_=omp_get_num_threads();
                    try {control();} catch(...) {failure=std::current_exception();}
                    active_=false;
                }
                // Waiting workers execute tasks until the controller leaves.
            }
            if(failure)std::rethrow_exception(failure);
            return;
        }
#else
        (void)threads;
#endif
        control();
    }
    template<class Work>
    void forEach(std::size_t count, Work&& work) {
        std::vector<std::exception_ptr> failures(count);
        auto invoke=[&](std::size_t i){
            try {work(i);}catch(...){failures[i]=std::current_exception();}
        };
#ifdef _OPENMP
        if(active_ && count>1) {
#pragma omp taskgroup
            {
                for(std::size_t i=0;i<count;++i) {
#pragma omp task firstprivate(i) shared(invoke)
                    invoke(i);
                }
            }
        } else
#endif
        {for(std::size_t i=0;i<count;++i)invoke(i);}
        for(const auto& failure:failures)if(failure)std::rethrow_exception(failure);
    }
};
} // namespace f3dgr
