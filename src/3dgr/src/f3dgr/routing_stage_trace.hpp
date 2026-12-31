#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace f3dgr::stage_trace {
// Layer-independent planar coverage. Canonical intervals make segment splitting,
// reversal and shared trunks irrelevant to the survival measurement.
struct Span {
    int die=0,direction=0,fixed=0,lo=0,hi=0;
    auto key() const {return std::tie(die,direction,fixed);}
    bool operator<(const Span& b) const {
        return std::tie(die,direction,fixed,lo,hi)<std::tie(b.die,b.direction,b.fixed,b.lo,b.hi);
    }
};
using Image=std::vector<Span>;
inline void add(Image& out,int die,int x0,int y0,int x1,int y1) {
    if(x0==x1 && y0==y1) return;
    if(x0!=x1 && y0!=y1) throw std::invalid_argument("non-rectilinear trace segment");
    const Span s{die,x0==x1?1:0,x0==x1?x0:y0,
                 std::min(x0==x1?y0:x0,x0==x1?y1:x1),
                 std::max(x0==x1?y0:x0,x0==x1?y1:x1)};
    if(!out.empty() && out.back().key()==s.key() &&
       s.lo<=out.back().hi && out.back().lo<=s.hi) {
        out.back().lo=std::min(out.back().lo,s.lo);out.back().hi=std::max(out.back().hi,s.hi);
    } else out.push_back(s);
}
inline void canonicalize(Image& image) {
    std::sort(image.begin(),image.end());std::size_t n=0;
    for(const Span s:image) {
        if(n && image[n-1].key()==s.key() && s.lo<=image[n-1].hi)
            image[n-1].hi=std::max(image[n-1].hi,s.hi);
        else image[n++]=s;
    }
    image.resize(n);
}
inline std::uint64_t length(const Image& image) {
    std::uint64_t n=0;for(const auto& s:image)n+=s.hi-s.lo;return n;
}
inline std::uint64_t overlap(const Image& a,const Image& b) {
    std::size_t i=0,j=0;std::uint64_t n=0;
    while(i<a.size() && j<b.size()) {
        if(a[i].key()<b[j].key()) {++i;continue;}
        if(b[j].key()<a[i].key()) {++j;continue;}
        n+=std::max(0,std::min(a[i].hi,b[j].hi)-std::max(a[i].lo,b[j].lo));
        if(a[i].hi<b[j].hi)++i;else ++j;
    }
    return n;
}
class Trace {
    std::ofstream stream_;
    std::map<int,Image> initial_,previous_;
public:
    bool active() const {return stream_.is_open();}
    void reset() {
        stream_.close();stream_.clear();initial_.clear();previous_.clear();
        if(const char* path=std::getenv("MYGR_ROUTE_STAGE_REPORT");path && *path) {
            stream_.open(path);
            if(!stream_)throw std::runtime_error("cannot write route stage report");
            stream_<<"stage\tnet\tprevious_edges\tcurrent_edges\tretained_edges\tinitial_edges\tretained_initial_edges\n";
        }
    }
    void record(const char* stage,std::map<int,Image> current) {
        if(!active())return;
        for(auto& entry:current)canonicalize(entry.second);
        if(initial_.empty())initial_=current;
        // Retain empty records for disappeared nets: absence must not look
        // like successful preservation of the remaining routes.
        for(const auto& entry:previous_)current.try_emplace(entry.first);
        for(const auto& [net,image]:current) {
            const auto& old=previous_[net];const auto& first=initial_[net];
            const auto a=length(old),b=length(image),kept=overlap(old,image);
            if(previous_.empty() || a!=b || kept!=a || std::string(stage)=="physical")
                stream_<<stage<<'\t'<<net<<'\t'<<a<<'\t'<<b<<'\t'<<kept<<'\t'
                       <<length(first)<<'\t'<<overlap(first,image)<<'\n';
        }
        stream_.flush();previous_=std::move(current);
    }
};
inline Trace trace;

// A fixed background plus the current route images must reproduce live demand.
// Capacity is immutable during a routing stage; occupancy changes separately.
class Ledger {
    std::vector<double> capacity_,background_;
public:
    bool active() const {return !capacity_.empty();}
    void capture(const std::vector<double>& capacity,const std::vector<double>& demand,
                 const std::vector<double>& routed) {
        if(capacity.size()!=demand.size() || demand.size()!=routed.size())
            throw std::logic_error("resource audit shape mismatch");
        capacity_=capacity;background_.resize(capacity.size());
        for(std::size_t i=0;i<capacity.size();++i) {
            if(!std::isfinite(capacity[i]) || capacity[i]<0 || !std::isfinite(demand[i]) ||
               !std::isfinite(routed[i]) || routed[i]<-1e-8 || demand[i]-routed[i]<-1e-8)
                throw std::logic_error("resource audit invalid initial demand");
            background_[i]=demand[i]-routed[i];
        }
    }
    void verify(const std::vector<double>& capacity,const std::vector<double>& demand,
                const std::vector<double>& routed) const {
        if(capacity!=capacity_ || demand.size()!=background_.size() || routed.size()!=demand.size())
            throw std::logic_error("resource audit capacity/shape changed");
        for(std::size_t i=0;i<demand.size();++i)
            if(!std::isfinite(demand[i]) || !std::isfinite(routed[i]) || routed[i]<-1e-8 ||
               std::abs(demand[i]-background_[i]-routed[i])>1e-7*(1+std::abs(demand[i])))
                throw std::logic_error("resource audit demand mismatch at "+std::to_string(i));
    }
};
} // namespace f3dgr::stage_trace
