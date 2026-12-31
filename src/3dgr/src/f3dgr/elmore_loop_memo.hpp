#pragma once

#include "elmore_loop_break.hpp"
#include <cstring>
#include <memory>
#include <mutex>

namespace f3dgr::elmore_loop_break {

// One bounded entry for a canonical electrical problem. Segment lists from
// materialization and from the saved route may differ while their normalized
// graph is identical. Compare every input field in order, including exact
// floating-point bits; a graph hash is never an equivalence proof. The returned
// keep vector applies to that exact edge sequence, not to an isomorphic graph.
// Geometry conversion, input validation and the final RC-tree checks remain
// outside this cache. No calibrated delay or STA snapshot is saved; electrical
// loads and objective weights are explicit parts of the exact input key.
class LoopBreakMemo {
    struct Entry { Problem problem; Execution execution; Result result; };
    std::mutex mutex_;
    std::unique_ptr<Entry> entry_;
    static bool bits(double a,double b) {
        return std::memcmp(&a,&b,sizeof(double))==0;
    }
    static bool same(const Execution& a,const Execution& b) {
        return a.parallel==b.parallel && a.min_nodes==b.min_nodes &&
            a.min_node_candidates==b.min_node_candidates &&
            a.min_candidates_per_task==b.min_candidates_per_task &&
            a.cycle_summary==b.cycle_summary &&
            a.check_cycle_summary==b.check_cycle_summary &&
            a.summary_min_nodes==b.summary_min_nodes &&
            a.summary_min_candidates==b.summary_min_candidates;
    }
    static bool same(const Problem& a,const Problem& b) {
        if(a.root!=b.root || !bits(a.driver_r,b.driver_r) ||
           a.max_rounds!=b.max_rounds || !bits(a.relative_tolerance,b.relative_tolerance) ||
           a.nodes.size()!=b.nodes.size() || a.edges.size()!=b.edges.size()) return false;
        for(std::size_t i=0;i<a.nodes.size();++i) {
            const auto& x=a.nodes[i];const auto& y=b.nodes[i];
            if(!bits(x.cap,y.cap) || !bits(x.weight,y.weight) || x.terminal!=y.terminal) return false;
        }
        for(std::size_t i=0;i<a.edges.size();++i) {
            const auto& x=a.edges[i];const auto& y=b.edges[i];
            if(x.a!=y.a || x.b!=y.b || !bits(x.r,y.r) || !bits(x.c,y.c) ||
               x.immutable!=y.immutable) return false;
        }
        return true;
    }
public:
    template<class Compute>
    Result get(const Problem& problem,const Execution& execution,bool& reused,Compute&& compute) {
        reused=false;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if(entry_ && same(problem,entry_->problem) && same(execution,entry_->execution)) {
                reused=true;
                return entry_->result;
            }
        }
        // Never hold the cache lock while the solver borrows OpenMP workers.
        Result result=compute();
        if(result.status==Status::Ok) {
            auto next=std::make_unique<Entry>(Entry{problem,execution,result});
            std::lock_guard<std::mutex> lock(mutex_);
            entry_=std::move(next);
        }
        return result;
    }
};

} // namespace f3dgr::elmore_loop_break
