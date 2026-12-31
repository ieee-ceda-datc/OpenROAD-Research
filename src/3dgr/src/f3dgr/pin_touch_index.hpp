#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace f3dgr::pin_touch_index {
inline bool enabled(){
    static const bool value=[]{const char* text=std::getenv("MYGR_PAT_INDEX");
        if(!text || std::string(text)=="0")return false;
        if(std::string(text)=="1")return true;
        throw std::runtime_error("MYGR_PAT_INDEX must be 0 or 1");}();
    return value;
}
struct Point{int x,y,index;};
// MYGR_PAT_INDEX=1 counters (never read by a decision): queries, candidates returned, pins not scanned, nanoseconds in the pin-touch loop.
inline std::atomic<long long> g_queries{0},g_candidates{0},g_avoided{0},g_nanos{0},g_lookups{0};
// Immutable spatial prefilter, never an alternative pin-touch rule. Returns
// candidate indices in ORIGINAL pin order; the old exact geometry/die/layer
// predicate is still applied to every returned pin by the caller.
class Index {
    struct Item{int fixed,along,index;};
    std::vector<Item> by_x_,by_y_;
    static bool less(const Item& a,const Item& b){return std::tie(a.fixed,a.along,a.index)<std::tie(b.fixed,b.along,b.index);}
public:
    explicit Index(const std::vector<Point>& pins){
        by_x_.reserve(pins.size());by_y_.reserve(pins.size());
        for(const auto& p:pins){by_x_.push_back({p.x,p.y,p.index});by_y_.push_back({p.y,p.x,p.index});}
        std::sort(by_x_.begin(),by_x_.end(),less);std::sort(by_y_.begin(),by_y_.end(),less);
    }
    std::vector<int> query(int x0,int y0,int x1,int y1,bool same_layer)const{
        std::vector<int> result;
        if((!same_layer && (x0!=x1 || y0!=y1)) || (x0!=x1 && y0!=y1))return result;
        const bool vertical=x0==x1;
        const auto& table=vertical?by_x_:by_y_;
        const int fixed=vertical?x0:y0;
        const int a=vertical?y0:x0,b=vertical?y1:x1;
        const int lo=std::min(a,b),hi=std::max(a,b);
        auto it=std::lower_bound(table.begin(),table.end(),std::pair<int,int>{fixed,lo},
            [](const Item& item,const std::pair<int,int>& key){return std::pair<int,int>{item.fixed,item.along}<key;});
        for(;it!=table.end() && it->fixed==fixed && it->along<=hi;++it)result.push_back(it->index);
        std::sort(result.begin(),result.end());return result;
    }
};
} // namespace f3dgr::pin_touch_index
