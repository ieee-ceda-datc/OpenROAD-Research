#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <queue>
#include <set>
#include <tuple>
#include <vector>

namespace f3dgr::heterogeneous_coarse {

// A two-portal path on exactly the same sparse H/V graph as die-local Maze.
// Portal endpoints become anchors before either graph is built. The search
// jointly chooses both legal sites and all three planar pieces; no nearest-
// site preselection or dense per-GCell search is performed.
class SparsePortalPairMaze {
 public:
    struct Stats {
        std::uint64_t vertices=0,arcs=0,expanded=0,labels=0;
        std::size_t portals=0;
        double cost=std::numeric_limits<double>::infinity();
    };
    template<class WirePrice,class PortalPrice>
    static bool route(const ResourceGraph& graph,Vertex source,Vertex target,
                      const std::vector<int>& sites,WirePrice wire_price,
                      PortalPrice portal_price,double turn,int home_landing_direction,
                      int away_landing_direction,Path& result,Stats& stats,
                      int interval=4,int offset=0,int margin=8,
                      bool use_lower_bound=true) {
        result={};stats={};
        const int home=source.die,away=1-home;
        if(graph.dies!=2 || home<0 || home>1 || target.die!=home ||
           !graph.inBounds(source) || !graph.inBounds(target) || sites.size()<2)
            return false;
        const int x0=std::max(0,std::min(source.point.x,target.point.x)-margin);
        const int x1=std::min(graph.x_size-1,std::max(source.point.x,target.point.x)+margin);
        const int y0=std::max(0,std::min(source.point.y,target.point.y)-margin);
        const int y1=std::min(graph.y_size-1,std::max(source.point.y,target.point.y)+margin);
        auto inside=[&](Vertex v) {return graph.inBounds(v) && v.point.x>=x0 &&
            v.point.x<=x1 && v.point.y>=y0 && v.point.y<=y1;};
        auto endpoint=[&](int q,int die) {
            const auto& p=graph.portals[q];return p.lower.die==die?p.lower:p.upper;
        };
        std::vector<int> available;
        std::map<int,double> fees;
        std::array<std::vector<Vertex>,2> anchors;
        anchors[home]={source,target};
        for(int q:sites) {
            if(q<0 || q>=(int)graph.portals.size()) continue;
            const auto& p=graph.portals[q];
            if(!p.available_for_new_routes || p.lower.die==p.upper.die || !inside(p.lower) || !inside(p.upper) ||
               graph.capacity({ResourceKind::Portal,q})<=0) continue;
            const double fee=portal_price(q);
            if(!std::isfinite(fee) || fee<0 || !fees.emplace(q,fee).second) continue;
            available.push_back(q);
            anchors[home].push_back(endpoint(q,home));
            anchors[away].push_back(endpoint(q,away));
        }
        if(available.size()<2) return false;
        // Explicit window boundaries ensure both dies have the same search
        // region even when their offset portal endpoints have different boxes.
        for(int die:{home,away}) {
            anchors[die].push_back({die,{x0,y0}});
            anchors[die].push_back({die,{x1,y1}});
        }
        std::array<DieLocalSparseMaze::SparseGraph,2> sparse;
        DieLocalSparseMaze maze(graph,interval,offset,turn,0);
        for(int die:{home,away}) {
            DieLocalSparseMaze::Stats part;
            if(!maze.buildSparseGraph(die,anchors[die],wire_price,sparse[die],part)) return false;
            stats.vertices+=part.vertices;stats.arcs+=part.arcs;
        }
        stats.portals=available.size();
        auto state=[&](Vertex v,int orientation) {
            const auto& s=sparse[v.die];
            const auto x=std::lower_bound(s.xs.begin(),s.xs.end(),v.point.x);
            const auto y=std::lower_bound(s.ys.begin(),s.ys.end(),v.point.y);
            if(x==s.xs.end() || y==s.ys.end() || *x!=v.point.x || *y!=v.point.y) return -1;
            return s.index(orientation,int(x-s.xs.begin()),int(y-s.ys.begin()));
        };
        std::array<std::map<int,std::vector<int>>,2> portals_at;
        for(int q:available) {
            portals_at[home][state(endpoint(q,home),home_landing_direction)].push_back(q);
            portals_at[away][state(endpoint(q,away),away_landing_direction)].push_back(q);
        }
        // A relaxed physical-distance potential uses the cheapest actual
        // sparse arc per grid coordinate and the cheapest legal portal fee.
        // Remaining portal offsets are subtracted, so even staggered landings
        // cannot make this exceed a feasible continuation. Turn costs and
        // entry != exit are relaxed. This bounds only the frozen search price;
        // complete logical RC/Ceff still decides candidate acceptance.
        double wx=std::numeric_limits<double>::infinity(),wy=wx,min_fee=wx;
        int max_dx=0,max_dy=0;
        if(use_lower_bound) {
            for(int die:{home,away}) for(int v=0;v<sparse[die].vertexCount();++v) {
                const Vertex a=sparse[die].vertex(die,v);
                sparse[die].forEachArc(v,[&](const auto& arc) {
                    if(!std::isfinite(arc.cost) || arc.cost<0) return;
                    const Vertex b=sparse[die].vertex(die,arc.to);
                    const int dx=std::abs(a.point.x-b.point.x),dy=std::abs(a.point.y-b.point.y);
                    if(dx) wx=std::min(wx,arc.cost/dx);
                    if(dy) wy=std::min(wy,arc.cost/dy);
                });
            }
            for(int q:available) {
                const auto& p=graph.portals[q];min_fee=std::min(min_fee,fees[q]);
                max_dx=std::max(max_dx,std::abs(p.lower.point.x-p.upper.point.x));
                max_dy=std::max(max_dy,std::abs(p.lower.point.y-p.upper.point.y));
            }
        }
        if(!std::isfinite(wx)) wx=0;
        if(!std::isfinite(wy)) wy=0;
        if(!std::isfinite(min_fee)) min_fee=0;
        std::array<std::vector<double>,3> lower;
        for(int phase=0;phase<3;++phase) {
            const int die=phase==1?away:home,remaining=2-phase;
            lower[phase].resize(sparse[die].vertexCount());
            for(int v=0;v<sparse[die].vertexCount();++v) {
                const Vertex at=sparse[die].vertex(die,v);
                const double h=wx*std::max(0,std::abs(at.point.x-target.point.x)-remaining*max_dx)+
                    wy*std::max(0,std::abs(at.point.y-target.point.y)-remaining*max_dy)+remaining*min_fee;
                lower[phase][v]=std::max(0.0,h-1e-12*(1.0+h));
            }
        }
        struct Label {double cost;int phase,vertex,entry,parent,portal;};
        std::vector<Label> labels;
        // In the away phase only the entry-site identity affects future
        // legality (exit != entry). The two cheapest distinct entries per
        // state therefore dominate all others for every possible exit.
        std::array<std::vector<std::array<int,2>>,3> best;
        for(int phase=0;phase<3;++phase)
            best[phase].assign(sparse[phase==1?away:home].vertexCount(),{{-1,-1}});
        using Item=std::pair<double,int>;
        std::priority_queue<Item,std::vector<Item>,std::greater<Item>> queue;
        auto insert=[&](double cost,int phase,int vertex,int entry,int parent,int portal) {
            if(!std::isfinite(cost) || cost<0 || vertex<0) return;
            auto& slots=best[phase][vertex];
            const int count=phase==1?2:1;
            int slot=-1;
            for(int i=0;i<count;++i) if(slots[i]>=0 && labels[slots[i]].entry==entry) {
                if(cost>=labels[slots[i]].cost-1e-12) return;
                slot=i;break;
            }
            if(slot<0) for(int i=0;i<count;++i) if(slots[i]<0) {slot=i;break;}
            if(slot<0) {
                slot=count==1?0:(labels[slots[0]].cost>labels[slots[1]].cost?0:1);
                if(cost>=labels[slots[slot]].cost-1e-12) return;
            }
            slots[slot]=int(labels.size());labels.push_back({cost,phase,vertex,entry,parent,portal});
            queue.push({cost+lower[phase][vertex],slots[slot]});
        };
        insert(0,0,state(source,0),-1,-1,-1);
        insert(0,0,state(source,1),-1,-1,-1);
        int goal=-1;
        while(!queue.empty()) {
            const int id=queue.top().second;queue.pop();
            const auto l=labels[id];const auto& slots=best[l.phase][l.vertex];
            if(slots[0]!=id && slots[1]!=id) continue;
            const double cost=l.cost;
            const int die=l.phase==1?away:home;
            const Vertex at=sparse[die].vertex(die,l.vertex);
            if(l.phase==2 && at==target) {goal=id;break;}
            ++stats.expanded;
            sparse[die].forEachArc(l.vertex,[&](const auto& arc) {
                if(std::isfinite(arc.cost) && arc.cost>=0)
                    insert(cost+arc.cost,l.phase,arc.to,l.entry,id,-1);
            });
            if(l.phase==2) continue;
            const auto found=portals_at[die].find(l.vertex);
            if(found==portals_at[die].end()) continue;
            for(int q:found->second) {
                if(l.phase==1 && q==l.entry) continue;
                const int next_die=l.phase==0?away:home;
                const int orientation=l.phase==0?away_landing_direction:home_landing_direction;
                insert(cost+fees[q],l.phase+1,state(endpoint(q,next_die),orientation),
                       l.phase==0?q:-1,id,q);
            }
        }
        stats.labels=labels.size();
        if(goal<0) return false;
        stats.cost=labels[goal].cost;
        std::vector<int> chain;
        for(int id=goal;id>=0;id=labels[id].parent) chain.push_back(id);
        std::reverse(chain.begin(),chain.end());
        result.vertices.push_back(source);
        for(std::size_t i=1;i<chain.size();++i) {
            const auto& l=labels[chain[i]];
            const int die=l.phase==1?away:home;
            const Vertex to=sparse[die].vertex(die,l.vertex);
            if(l.portal>=0) {
                result.steps.push_back({result.vertices.back(),to,{ResourceKind::Portal,l.portal}});
                result.vertices.push_back(to);continue;
            }
            while(result.vertices.back()!=to) {
                const Vertex from=result.vertices.back();Vertex next=from;
                if(next.point.x!=to.point.x) next.point.x+=next.point.x<to.point.x?1:-1;
                else next.point.y+=next.point.y<to.point.y?1:-1;
                ResourceRef resource;
                if(!graph.resourceBetween(from,next,resource) || resource.kind==ResourceKind::Portal)
                    return false;
                result.steps.push_back({from,next,resource});result.vertices.push_back(next);
            }
        }
        std::set<Vertex> unique(result.vertices.begin(),result.vertices.end());
        if(unique.size()!=result.vertices.size()) {result={};return false;}
        return !result.steps.empty() && result.vertices.back()==target;
    }
};
} // namespace f3dgr::heterogeneous_coarse
