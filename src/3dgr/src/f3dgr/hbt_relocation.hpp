#pragma once

#include "integration.hpp"
#include <array>
#include <climits>
#include <functional>

namespace f3dgr::hbt_relocation {

using Node = std::array<int, 3>; // physical db layer, GCell x/y
using Edge = std::pair<Node, Node>;
inline Edge edge(Node a, Node b) { return a < b ? Edge{a,b} : Edge{b,a}; }

// H3D III-C, Eq. (7): optimize HBT and Steiner locations together on a
// fixed tree. Pins have singleton domains, HBTs have legal available sites,
// and Steiner nodes have candidate uniform-grid positions. The caller owns
// domain generation (optimal regions + spatial queries in the full flow).
// This is exact on those domains, not a timing objective or an RSMT solver.
struct InitialTreePlacement {
    bool feasible=false;
    double wirelength=0.0;
    std::vector<int> choice;
    std::size_t evaluated_pairs=0;
};
template <class EdgeCost>
inline InitialTreePlacement solveInitialTree(
    const std::vector<std::vector<int>>& adjacency,
    const std::vector<int>& domain_sizes, EdgeCost edge_cost) {
    InitialTreePlacement result;
    const int n=int(adjacency.size());
    if(n==0 || int(domain_sizes.size())!=n) return result;
    std::vector<int> parent(n,-2),order{0};parent[0]=-1;
    for(std::size_t i=0;i<order.size();++i) {
        const int v=order[i];
        if(domain_sizes[v]<=0) return result;
        for(int w:adjacency[v]) {
            if(w<0 || w>=n || w==v) return result;
            if(std::count(adjacency[w].begin(),adjacency[w].end(),v)!=1) return result;
            if(w==parent[v]) continue;
            if(parent[w]!=-2) return result;
            parent[w]=v;order.push_back(w);
        }
    }
    if(int(order.size())!=n) return result;
    const double inf=std::numeric_limits<double>::infinity();
    std::vector<std::vector<double>> cost(n);
    // traceback[v][parent choice] is v's minimizing location. A different
    // parent position can select a different child HBT/Steiner location.
    std::vector<std::vector<int>> traceback(n);
    for(auto it=order.rbegin();it!=order.rend();++it) {
        const int v=*it;cost[v].assign(domain_sizes[v],0.0);
        for(int w:adjacency[v]) if(parent[w]==v) {
            traceback[w].assign(domain_sizes[v],-1);
            for(int s=0;s<domain_sizes[v];++s) {
                double best=inf;int chosen=-1;
                for(int t=0;t<domain_sizes[w];++t) {
                    const double candidate=cost[w][t]+edge_cost(v,s,w,t);
                    ++result.evaluated_pairs;
                    if(candidate<best) {best=candidate;chosen=int(t);}
                }
                cost[v][s]+=best;traceback[w][s]=chosen;
            }
        }
    }
    result.choice.assign(n,-1);
    result.choice[0]=int(std::min_element(cost[0].begin(),cost[0].end())-cost[0].begin());
    result.wirelength=cost[0][result.choice[0]];
    result.feasible=std::isfinite(result.wirelength);
    if(!result.feasible) {result.choice.clear();return result;}
    for(int v:order) if(parent[v]>=0)
        result.choice[v]=traceback[v][result.choice[parent[v]]];
    return result;
}
inline InitialTreePlacement placeInitialTree(
    const std::vector<std::vector<int>>& adjacency,
    const std::vector<std::vector<std::array<int,2>>>& domains) {
    std::vector<int> sizes;
    for(const auto& d:domains) sizes.push_back(int(d.size()));
    return solveInitialTree(adjacency,sizes,[&](int v,int s,int w,int t) {
        const auto a=domains[v][s],b=domains[w][t];
        return std::abs(double(a[0])-b[0])+std::abs(double(a[1])-b[1]);
    });
}

struct InitialPlanarTree {
    std::vector<std::array<int,2>> nodes;
    std::vector<std::pair<int,int>> edges;
};
struct InitialPlacementStats {
    int supported=0, unsupported=0, optimized=0, moved=0;
    std::size_t pairs=0;
    double wire_before_um=0, wire_after_um=0;
    std::map<int,InitialPlanarTree> seeds;
};

// Same XY stride as build_routing_database(), computed before its resource
// allocation. The topology helper decodes XY with this stride, not db::Y
// unconditionally (all routed layers may have smaller heterogeneous grids).
inline int initialTreeGridStride(const embedded::Problem& p) {
    if(p.y_grids<=0)throw std::invalid_argument("invalid initial-tree grid height");
    if(!p.three_d.enabled||!p.three_d.has_grid_config)return p.y_grids;
    int stride=0;
    for(int layer=1;layer<int(p.layers.size());++layer) {
        if(layer>=int(p.three_d.layer_grid_y.size()))
            throw std::invalid_argument("missing initial-tree layer grid height");
        const int y=p.three_d.layer_grid_y[layer];
        if(y<=0||y>p.y_grids)throw std::invalid_argument("invalid initial-tree layer grid height");
        stride=std::max(stride,y);
    }
    if(stride<=0)throw std::invalid_argument("missing initial-tree routing layers");
    return stride;
}

// Separate the boundary leaf from its first retained branch/pin. Unit edges
// split crossings and long segments consistently. Other terminals are never
// removed; a boundary sharing a node with another terminal is not a leaf move.
struct Stem {
    bool valid = false;
    Node attachment{};
    std::vector<Edge> retained;
};
inline Stem detachStem(const std::vector<Edge>& segments, Node pin,
                       const std::set<Node>& protected_pins) {
    Stem out;
    if (protected_pins.count(pin)) return out;
    std::set<Edge> edges;
    std::map<Node,std::set<Node>> adj;
    for (auto [a,b] : segments) {
        int axis=-1;
        for (int k=0;k<3;++k) if (a[k]!=b[k]) {
            if (axis>=0) return out;
            axis=k;
        }
        if (axis<0) continue;
        while(a!=b) {
            Node n=a; n[axis]+=a[axis]<b[axis]?1:-1;
            edges.insert(edge(a,n)); adj[a].insert(n); adj[n].insert(a); a=n;
        }
    }
    if (adj[pin].size()!=1) return out;
    Node p=pin;
    while (!protected_pins.count(p) && adj[p].size()==1) {
        const Node n=*adj[p].begin();
        edges.erase(edge(p,n)); adj[p].erase(n); adj[n].erase(p); p=n;
    }
    if (p==pin) return out;
    out.valid=true; out.attachment=p;
    // Compress the retained unit graph back to maximal collinear intervals;
    // route-slot use must not grow with the number of GCells in an old wire.
    std::map<std::tuple<int,int,int>,std::vector<std::pair<int,int>>> lines;
    for(const auto& e:edges) {
        int k=0;while(k<3 && e.first[k]==e.second[k])++k;
        const int u=(k+1)%3,v=(k+2)%3;
        lines[{k,e.first[u],e.first[v]}].push_back({e.first[k],e.second[k]});
    }
    for(auto& [key,intervals]:lines) {
        std::sort(intervals.begin(),intervals.end());
        int lo=intervals.front().first,hi=intervals.front().second;
        const auto emit=[&](int a,int b) {
            Node p{},q{};const int k=std::get<0>(key),u=(k+1)%3,v=(k+2)%3;
            p[u]=q[u]=std::get<1>(key);p[v]=q[v]=std::get<2>(key);p[k]=a;q[k]=b;
            out.retained.push_back({p,q});
        };
        for(std::size_t i=1;i<intervals.size();++i) {
            if(intervals[i].first<=hi)hi=std::max(hi,intervals[i].second);
            else {emit(lo,hi);lo=intervals[i].first;hi=intervals[i].second;}
        }
        emit(lo,hi);
    }
    return out;
}

struct Endpoint { int net=-1, terminal=-1; };
struct Bond {
    embedded::Problem::ExistingHbt original;
    int bx=0, by=0;
    std::vector<Endpoint> ends;
    std::vector<Node> original_access;
};

// A row index is shared by all bonds. Query only the nearest available site
// in each octant around an anchor, plus the incumbent. No per-bond grid scan.
class Plan {
public:
    embedded::Problem* problem=nullptr;
    // Initial placement can be evaluated independently of later route-based
    // relocation. Both modes keep the same boundary identities and output.
    bool refine_after_routing=true;
    std::vector<Bond> bonds;
    std::vector<std::map<int,std::set<int>>> free_rows;

    explicit Plan(embedded::Problem& p, bool refine=true)
        : problem(&p), refine_after_routing(refine) {
        if (pin3dMode() && (p.hbt_pitch_x_dbu <= 0 || p.hbt_pitch_y_dbu <= 0))
            throw std::invalid_argument("Pin3D requires positive HBT pitches in DBU");
        std::set<std::tuple<int,int,int>> occupied;
        free_rows.resize(p.three_d.bonding_resources.size());
        for (int r=0;r<int(free_rows.size());++r) {
            const auto& br=p.three_d.bonding_resources[r];
            const std::set<std::pair<int,int>> blocked(br.blocked_sites.begin(),br.blocked_sites.end());
            if (pin3dMode() && (blocked.size()!=br.blocked_sites.size() ||
                    !(br.pitch_x>0) || !(br.pitch_y>0)))
                throw std::invalid_argument("Repeated Pin3D mask site or invalid pitch");
            for(int x=0;x<br.num_x;++x) for(int y=0;y<br.num_y;++y)
                if(!blocked.count({x,y})) free_rows[r][x].insert(y);
        }
        std::map<std::string,std::vector<Endpoint>> by_instance;
        for(int n=0;n<int(p.nets.size());++n)
            for(int t=0;t<int(p.nets[n].terminals.size());++t) {
                const auto& terminal=p.nets[n].terminals[t];
                if(terminal.is_hbt_boundary) by_instance[terminal.hbt_instance_name].push_back({n,t});
            }
        for(const auto& h:p.existing_hbts) {
            Bond b; b.original=h; b.bx=h.bx; b.by=h.by;
            if (pin3dMode()) {
                const auto& br = p.three_d.bonding_resources.at(h.resource);
                if (h.bx<0 || h.by<0 || h.bx>=br.num_x || h.by>=br.num_y ||
                    !br.isBlockedSite(h.bx,h.by) || !occupied.emplace(h.resource,h.bx,h.by).second)
                    throw std::invalid_argument("Invalid Pin3D occupied HBT site: "+h.instance_name);
            }
            b.ends=by_instance[h.instance_name];
            if(b.ends.size()!=2) throw std::invalid_argument("HBT relocation requires both subnet endpoints: "+h.instance_name);
            for(const auto& e:b.ends) {
                const auto& t=p.nets[e.net].terminals[e.terminal];
                const auto& ap=t.access_points.at(t.preferred_access_point>=0?t.preferred_access_point:0);
                if (pin3dMode() && (t.access_points.size()!=1 ||
                    access(b,h.bx,h.by,e)!=Node{ap.layer,ap.x,ap.y}))
                    throw std::invalid_argument("Pin3D HBT access disagrees with grid: "+h.instance_name);
                b.original_access.push_back({ap.layer,ap.x,ap.y});
            }
            bonds.push_back(std::move(b));
        }
    }
    Node access(const Bond& b, int bx, int by, const Endpoint& e) const {
        const auto& t=problem->nets[e.net].terminals[e.terminal];
        if (pin3dMode()) {
            // Both dies use one uniform GR grid with a possibly clipped last
            // cell. Integer division assigns a site on a grid edge exactly.
            const auto& br=problem->three_d.bonding_resources.at(b.original.resource);
            const auto cell=[](int start,int delta,int pitch,double step,int origin,int n) {
                const long long tile=std::llround(pitch/step);
                const long long v=static_cast<long long>(start)+static_cast<long long>(delta)*pitch-origin;
                if (tile<=0 || std::abs(tile*step-pitch)>1e-6 || v<0 || v/tile>=n)
                    throw std::invalid_argument("Invalid Pin3D HBT grid projection");
                return int(v/tile);
            };
            const auto& h=b.original;
            return {t.access_points.front().layer,
                cell(h.x_dbu,bx-h.bx,problem->hbt_pitch_x_dbu,br.pitch_x,problem->grid_origin_x_dbu,problem->x_grids),
                cell(h.y_dbu,by-h.by,problem->hbt_pitch_y_dbu,br.pitch_y,problem->grid_origin_y_dbu,problem->y_grids)};
        }
        if(bx==b.original.bx && by==b.original.by)
            for(int i=0;i<int(b.ends.size());++i)
                if(b.ends[i].net==e.net && b.ends[i].terminal==e.terminal) return b.original_access[i];
        const int l=t.access_points.front().layer;
        const int die=problem->three_d.layer_to_die[l];
        const auto loc=problem->three_d.bondingSitePhysicalLocation(b.original.resource,bx,by);
        const auto g=problem->three_d.nearestGridFromPhysical(die,l,loc);
        return {l,g.x,g.y};
    }
    bool available(const Bond& b, int x, int y) const {
        if(x==b.bx && y==b.by) return true;
        const auto& rows=free_rows[b.original.resource];
        const auto row=rows.find(x);
        return row!=rows.end() && row->second.count(y);
    }
    std::vector<std::pair<int,int>> candidates(const Bond& b) const {
        const auto& br=problem->three_d.bonding_resources[b.original.resource];
        double sx=0,sy=0;int count=0;
        for(const auto& e:b.ends) {
            int loX=INT_MAX,hiX=INT_MIN,loY=INT_MAX,hiY=INT_MIN;
            const auto& net=problem->nets[e.net];
            for(int t=0;t<int(net.terminals.size());++t) if(t!=e.terminal) {
                const auto& pin=net.terminals[t];
                const auto& a=pin.access_points[pin.preferred_access_point>=0?pin.preferred_access_point:0];
                loX=std::min(loX,a.x);hiX=std::max(hiX,a.x);loY=std::min(loY,a.y);hiY=std::max(hiY,a.y);
            }
            if(loX<=hiX) { sx+=.5*(loX+hiX);sy+=.5*(loY+hiY);++count; }
        }
        const int ax=count?int(std::lround((sx/count-br.origin_x)/br.pitch_x)):b.bx;
        const int ay=count?int(std::lround((sy/count-br.origin_y)/br.pitch_y)):b.by;
        std::map<std::pair<int,int>,std::pair<long long,std::pair<int,int>>> nearest;
        for(const auto& [x,ys]:free_rows[b.original.resource]) {
            const auto it=ys.lower_bound(ay);
            std::vector<int> test;
            if(it!=ys.end()) {test.push_back(*it);if(*it==ay && std::next(it)!=ys.end())test.push_back(*std::next(it));}
            if(it!=ys.begin()) test.push_back(*std::prev(it));
            for(int y:test) {
                const auto oct=std::make_pair((x>ax)-(x<ax),(y>ay)-(y<ay));
                const auto value=std::make_pair(std::llabs(x-ax)+std::llabs(y-ay),std::make_pair(x,y));
                if(!nearest.count(oct)||value<nearest[oct]) nearest[oct]=value;
            }
        }
        std::set<std::pair<int,int>> result{{b.bx,b.by}};
        for(const auto& [oct,v]:nearest) result.insert(v.second);
        return {result.begin(),result.end()};
    }
    void move(Bond& b,int x,int y) {
        if(!available(b,x,y)) throw std::invalid_argument("occupied HBT relocation site");
        auto& br=problem->three_d.bonding_resources[b.original.resource];
        std::vector<Node> ap;
        for(const auto& e:b.ends) ap.push_back(access(b,x,y,e));
        free_rows[b.original.resource][b.bx].insert(b.by);
        free_rows[b.original.resource][x].erase(y);
        auto& blocked=br.blocked_sites;
        const auto old=std::find(blocked.begin(),blocked.end(),std::make_pair(b.bx,b.by));
        if(old==blocked.end()) throw std::logic_error("HBT occupancy lost");
        *old={x,y}; b.bx=x;b.by=y;
        for(int i=0;i<int(b.ends.size());++i) {
            const auto e=b.ends[i];auto& t=problem->nets[e.net].terminals[e.terminal];
            t.access_points={{ap[i][0],ap[i][1],ap[i][2]}};t.preferred_access_point=0;
        }
    }
    // Initial placement uses a cheap two-subnet HPWL lower bound. It is a
    // planning seed, not the final physical/timing objective. Real routes are
    // built at these positions, then refined using complete route J.
    int initializePositions() {
        int moved=0;
        auto score=[&](const Bond& b,int x,int y) {
            double total=0;
            for(const auto& e:b.ends) {
                const Node a=access(b,x,y,e);
                if(a[1]<0||a[1]>=problem->x_grids||a[2]<0||a[2]>=problem->y_grids)
                    return std::numeric_limits<double>::infinity();
                int lx=a[1],hx=a[1],ly=a[2],hy=a[2];
                const auto& net=problem->nets[e.net];
                for(int t=0;t<int(net.terminals.size());++t) if(t!=e.terminal) {
                    const auto& pin=net.terminals[t];
                    const auto& q=pin.access_points[pin.preferred_access_point>=0?pin.preferred_access_point:0];
                    lx=std::min(lx,q.x);hx=std::max(hx,q.x);ly=std::min(ly,q.y);hy=std::max(hy,q.y);
                }
                for(int k=lx;k<hx;++k) total+=problem->x_edge_lengths.at(k);
                for(int k=ly;k<hy;++k) total+=problem->y_edge_lengths.at(k);
            }
            return total;
        };
        // MYGR_HBT_DRTILE=1 (default off): among two-subnet-HPWL-equal sites,
        // prefer the one whose subnets touch fewer TritonRoute DR workers.
        // A worker is a 7x7-GCell tile (FlexDR.cpp strategy rows 0-2, offsets
        // 0/-2/-5, all RipUpMode::ALL); a net enters every worker its guides
        // intersect (FlexDR_init.cpp:264-277). Per subnet, a connected tree in
        // bbox [lx,hx]x[ly,hy] touches at least (TX(hx)-TX(lx))+(TY(hy)-TY(ly))+1
        // tiles per iteration; the key sums that over both subnets and the three
        // offsets. Lexicographic second key: HPWL is never traded for tiles.
        static const bool drtile=[]{const char* e=std::getenv("MYGR_HBT_DRTILE");return e&&std::atoi(e)!=0;}();
        auto tiles=[&](const Bond& b,int x,int y) {
            long long total=0;
            for(const auto& e:b.ends) {
                const Node a=access(b,x,y,e);
                if(a[1]<0||a[1]>=problem->x_grids||a[2]<0||a[2]>=problem->y_grids) return LLONG_MAX/4;
                int lx=a[1],hx=a[1],ly=a[2],hy=a[2];
                const auto& net=problem->nets[e.net];
                for(int t=0;t<int(net.terminals.size());++t) if(t!=e.terminal) {
                    const auto& pin=net.terminals[t];
                    const auto& q=pin.access_points[pin.preferred_access_point>=0?pin.preferred_access_point:0];
                    lx=std::min(lx,q.x);hx=std::max(hx,q.x);ly=std::min(ly,q.y);hy=std::max(hy,q.y);
                }
                for(int off:{0,-2,-5}) {
                    const auto tile=[&](int g){return (g-off)/7;};
                    total+=(tile(hx)-tile(lx))+(tile(hy)-tile(ly))+1;
                }
            }
            return total;
        };
        long long tiles_before=0,tiles_after=0;int tie_moves=0;
        for(auto& b:bonds) {
            double best=score(b,b.bx,b.by);auto chosen=std::make_pair(b.bx,b.by);
            long long best_tiles=drtile?tiles(b,b.bx,b.by):0;
            if(drtile)tiles_before+=best_tiles;
            bool by_tile=false;
            for(auto [x,y]:candidates(b)) {
                const double value=score(b,x,y);
                if(value<best-1e-9) {best=value;chosen={x,y};by_tile=false;if(drtile)best_tiles=tiles(b,x,y);}
                else if(drtile&&value<=best+1e-9) {
                    const long long t=tiles(b,x,y);
                    if(t<best_tiles) {best_tiles=t;chosen={x,y};by_tile=true;}
                }
            }
            if(drtile){tiles_after+=best_tiles;tie_moves+=by_tile?1:0;}
            if(chosen!=std::make_pair(b.bx,b.by)) {move(b,chosen.first,chosen.second);++moved;}
        }
        if(drtile)std::printf("    [hbt-drtile] bonds=%zu moved=%d tie_moves=%d tiles_before=%lld tiles_after=%lld tile=7 offsets=0,-2,-5 key=hpwl_then_drtiles\n",
            bonds.size(),moved,tie_moves,tiles_before,tiles_after);
        return moved;
    }
    // Connect the two real input-net trees through their mandatory bond and
    // solve HBT/Steiner positions together. Pin domains remain singletons.
    // This bounded-domain H3D geometry step keeps input-net ownership intact;
    // it is not the subsequent whole-logical-net electrical optimization.
    // Multiple-bond components are retained unchanged until their shared-site
    // constraints are handled jointly, rather than independently moving them.
    template <class BuildTree>
    InitialPlacementStats initializeTreePositions(BuildTree build_tree) {
        using XY=std::array<int,2>;
        InitialPlacementStats stats;
        std::vector<int> bond_count(problem->nets.size(),0);
        for(const auto& b:bonds) for(const auto& e:b.ends) ++bond_count[e.net];
        std::vector<double> xp(problem->x_grids,0),yp(problem->y_grids,0);
        const double unit=std::max(1,problem->db_units_per_micron);
        for(int x=1;x<int(xp.size());++x)xp[x]=xp[x-1]+problem->x_edge_lengths.at(x-1)/unit;
        for(int y=1;y<int(yp.size());++y)yp[y]=yp[y-1]+problem->y_edge_lengths.at(y-1)/unit;
        const auto inside=[&](XY p) {return p[0]>=0&&p[1]>=0&&p[0]<int(xp.size())&&p[1]<int(yp.size());};
        const auto length=[&](XY a,XY b) {return std::abs(xp[a[0]]-xp[b[0]])+std::abs(yp[a[1]]-yp[b[1]]);};
        for(auto& b:bonds) {
            if(b.ends[0].net==b.ends[1].net||bond_count[b.ends[0].net]!=1||bond_count[b.ends[1].net]!=1) {
                ++stats.unsupported;continue;
            }
            std::array<int,2> dies{-1,-1};
            bool die_local=true;
            for(int k=0;k<2;++k)for(const auto& t:problem->nets[b.ends[k].net].terminals) {
                if(t.access_points.empty()) {die_local=false;continue;}
                for(const auto& a:t.access_points) {
                    if(a.layer<0||a.layer>=int(problem->three_d.layer_to_die.size())) {die_local=false;continue;}
                    const int die=problem->three_d.layer_to_die[a.layer];
                    if(die<0||(dies[k]>=0&&dies[k]!=die))die_local=false;
                    dies[k]=die;
                }
            }
            if(!die_local||dies[0]<0||dies[1]<0||dies[0]==dies[1]) {++stats.unsupported;continue;}
            std::array<InitialPlanarTree,2> trees{build_tree(b.ends[0].net),build_tree(b.ends[1].net)};
            bool valid=true;
            // A domain entry holds both die projections. Ordinary tree nodes
            // use only their own side; the single shared HBT uses both.
            using Location=std::array<XY,2>;
            std::vector<std::vector<Location>> domains;
            std::vector<std::vector<int>> adj;
            std::map<std::pair<int,int>,int> edge_side;
            std::array<std::vector<int>,2> ids;
            std::array<int,2> boundary{-1,-1};
            std::array<std::set<XY>,2> pins;
            const auto add_edge=[&](int v,int w,int side) {
                adj[v].push_back(w);adj[w].push_back(v);
                edge_side[std::minmax(v,w)]=side;
            };
            for(int k=0;k<2&&valid;++k) {
                const auto& tree=trees[k];
                if(tree.nodes.empty()) {valid=false;break;}
                const auto& net=problem->nets[b.ends[k].net];
                for(const auto& t:net.terminals) if(!t.is_hbt_boundary) {
                    if(t.access_points.empty()) {valid=false;break;}
                    const auto& a=t.access_points.at(t.preferred_access_point>=0?t.preferred_access_point:0);
                    pins[k].insert({a.x,a.y});
                }
                const auto a=access(b,b.bx,b.by,b.ends[k]);
                for(const auto p:tree.nodes) {
                    if(!inside(p)) {valid=false;break;}
                    ids[k].push_back(int(adj.size()));adj.emplace_back();domains.push_back({Location{p,p}});
                    if(p==XY{a[1],a[2]}) boundary[k]=ids[k].back();
                }
                if(!valid||boundary[k]<0) {valid=false;break;}
                for(auto [v,w]:tree.edges) {
                    if(v<0||w<0||v>=int(ids[k].size())||w>=int(ids[k].size())) {valid=false;break;}
                    add_edge(ids[k][v],ids[k][w],k);
                }
                for(const auto p:pins[k]) if(std::find(tree.nodes.begin(),tree.nodes.end(),p)==tree.nodes.end()) valid=false;
            }
            if(!valid) {++stats.unsupported;continue;}
            const int h=int(adj.size());adj.emplace_back();domains.emplace_back();
            const auto sites=candidates(b);
            std::vector<std::pair<int,int>> legal_sites;
            // Incumbent first gives stable tie-breaking and keeps a feasible
            // fallback even when the legal free-site index is empty.
            std::vector<std::pair<int,int>> ordered{{b.bx,b.by}};
            for(auto s:sites) if(s!=ordered.front())ordered.push_back(s);
            for(auto [x,y]:ordered) if(available(b,x,y)) {
                const auto a=access(b,x,y,b.ends[0]),z=access(b,x,y,b.ends[1]);
                const Location loc{XY{a[1],a[2]},XY{z[1],z[2]}};
                if(inside(loc[0])&&inside(loc[1])) {domains[h].push_back(loc);legal_sites.push_back({x,y});}
            }
            if(domains[h].empty()) {++stats.unsupported;continue;}
            for(int k=0;k<2;++k)add_edge(boundary[k],h,k);
            const auto original=domains;
            for(int k=0;k<2;++k) for(int v:ids[k]) {
                const XY p=original[v][0][k];
                if(pins[k].count(p))continue;
                std::set<XY> points{p};
                std::vector<int> xs{p[0]},ys{p[1]};
                for(int w:adj[v]) {
                    const auto q=original[w][0][k];xs.push_back(q[0]);ys.push_back(q[1]);
                    if(w==h)for(const auto& loc:original[h])points.insert(loc[k]);
                }
                std::sort(xs.begin(),xs.end());std::sort(ys.begin(),ys.end());
                // Neighbor-coordinate candidates include the local median
                // region corners and the incumbent, not a full-grid sweep.
                for(int x:xs)for(int y:ys)points.insert({x,y});
                for(const auto q:points) if(q!=p)domains[v].push_back(Location{q,q});
            }
            std::vector<int> sizes;for(const auto& d:domains)sizes.push_back(int(d.size()));
            const auto cost=[&](int v,int s,int w,int t) {
                const int side=edge_side.at(std::minmax(v,w));
                return length(domains[v][s][side],domains[w][t][side]);
            };
            const auto chosen=solveInitialTree(adj,sizes,cost);
            if(!chosen.feasible) {++stats.unsupported;continue;}
            double before=0;for(const auto& item:edge_side)before+=cost(item.first.first,0,item.first.second,0);
            ++stats.supported;stats.pairs+=chosen.evaluated_pairs;
            stats.wire_before_um+=before;
            if(!(chosen.wirelength<before-1e-9)) {stats.wire_after_um+=before;continue;}
            // Merge zero-length/coincident vertices, then check each actual
            // output tree before changing the shared site or either subnet.
            std::array<InitialPlanarTree,2> result;
            for(int k=0;k<2&&valid;++k) {
                std::map<XY,int> index;
                const auto node=[&](XY p) {auto it=index.find(p);if(it!=index.end())return it->second;const int v=int(index.size());index[p]=v;result[k].nodes.push_back(p);return v;};
                for(int v:ids[k])node(domains[v][chosen.choice[v]][k]);
                std::set<std::pair<int,int>> edges;
                for(const auto& [e,side]:edge_side) if(side==k) {
                    const int v=node(domains[e.first][chosen.choice[e.first]][k]);
                    const int w=node(domains[e.second][chosen.choice[e.second]][k]);
                    if(v!=w)edges.insert(std::minmax(v,w));
                }
                result[k].edges.assign(edges.begin(),edges.end());
                std::vector<std::vector<int>> check(index.size());
                for(auto [v,w]:edges) {check[v].push_back(w);check[w].push_back(v);}
                std::vector<int> singleton(index.size(),1);
                valid=solveInitialTree(check,singleton,[](int,int,int,int){return 0.0;}).feasible;
                for(const auto p:pins[k])if(!index.count(p))valid=false;
            }
            if(!valid) {stats.wire_after_um+=before;continue;}
            const auto site=legal_sites[chosen.choice[h]];
            if(site!=std::make_pair(b.bx,b.by)) {move(b,site.first,site.second);++stats.moved;}
            for(int k=0;k<2;++k)stats.seeds[b.ends[k].net]=std::move(result[k]);
            ++stats.optimized;stats.wire_after_um+=chosen.wirelength;
        }
        return stats;
    }
    std::vector<api::ExistingHbtMove> moves() const {
        std::vector<api::ExistingHbtMove> out;
        const int px=problem->hbt_pitch_x_dbu>0?problem->hbt_pitch_x_dbu:problem->hbt_pitch_dbu;
        const int py=problem->hbt_pitch_y_dbu>0?problem->hbt_pitch_y_dbu:problem->hbt_pitch_dbu;
        for(const auto& b:bonds) if(b.bx!=b.original.bx||b.by!=b.original.by)
            out.push_back({b.original.instance_name,b.original.x_dbu,b.original.y_dbu,
                b.original.x_dbu+(b.bx-b.original.bx)*px,
                b.original.y_dbu+(b.by-b.original.by)*py});
        return out;
    }
};
} // namespace f3dgr::hbt_relocation
