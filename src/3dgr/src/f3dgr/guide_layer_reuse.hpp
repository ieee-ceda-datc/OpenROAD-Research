#pragma once
#include "guide_refinement_geometry.hpp"

namespace f3dgr::guide_post {
// Keep the physical layer choices already present on unchanged XY edges.
// New edges use the existing die-local pair. A small tree DP minimizes the
// total via span at junctions, including real pin contacts; no global layer
// ordering or high-metal reward is assumed for the mirrored F2F stack.
class GuideLayerReuse {
  using Edge = std::pair<Point, Point>;
  std::map<Edge, unsigned> layers_;
  static Edge key(Point a, Point b) { return a < b ? Edge{a,b} : Edge{b,a}; }
public:
  explicit GuideLayerReuse(const std::vector<Box>& original) {
    for (auto b : original) {
      if (b.L < 2 || b.L > 40 || b.L % 2)
        throw std::invalid_argument("guide layer reuse: invalid layer");
      const unsigned bit = 1u << (b.L / 2 - 1);
      if (horizontal(b.L)) {
        for (int y=b.y1; y<=b.y2; ++y)
          for (int x=b.x1; x<b.x2; ++x)
            layers_[key({x,y},{x+1,y})] |= bit;
      } else {
        for (int x=b.x1; x<=b.x2; ++x)
          for (int y=b.y1; y<b.y2; ++y)
            layers_[key({x,y},{x,y+1})] |= bit;
      }
    }
  }

  std::vector<Box> emit(const Tree2d& tree, const std::vector<Cell>& pins,
                        int hL, int vL) const {
    if (tree.empty()) return {};
    const int die = hL > 20;
    const auto [lo,hi] = dieRange(die);
    if (vL < lo || vL > hi || !horizontal(hL) || horizontal(vL))
      throw std::invalid_argument("guide layer reuse: invalid die pair");
    constexpr int nlayer=10, inf=100000000;
    struct Node {
      Point at;
      int parent=-1, pin_lo=nlayer, pin_hi=-1;
      unsigned allowed=0;
      std::vector<int> children;
      std::array<int,nlayer> cost;
      std::array<std::pair<int,int>,nlayer> span;
    };
    std::vector<Node> nodes;
    std::map<Point,int> ids;
    for (const auto& [p,parent]:tree) {
      ids.emplace(p,int(nodes.size()));
      Node n; n.at=p; n.cost.fill(inf); nodes.push_back(n);
    }
    int root=-1;
    for (const auto& [p,parent]:tree) {
      auto& n=nodes[ids.at(p)];
      if (!parent) {
        if (root>=0) throw std::invalid_argument("guide layer reuse: multiple roots");
        root=ids.at(p); continue;
      }
      n.parent=ids.at(*parent);
      nodes[n.parent].children.push_back(ids.at(p));
      if (p[0]!=(*parent)[0] && p[1]!=(*parent)[1])
        throw std::invalid_argument("guide layer reuse: non-Manhattan edge");
      const bool h=p[1]==(*parent)[1];
      unsigned shared=(1u<<20)-1;
      Point q=p;
      while(q!=*parent) {
        Point next=q;
        const int axis=h?0:1;
        next[axis]+=q[axis]<(*parent)[axis]?1:-1;
        const auto it=layers_.find(key(q,next));
        shared &= it==layers_.end()?0:it->second;
        q=next;
      }
      for(int k=0;k<nlayer;++k) {
        const int L=lo+2*k;
        if(horizontal(L)==h && (shared&(1u<<(L/2-1))))n.allowed|=1u<<k;
      }
      if(!n.allowed)n.allowed=1u<<(((h?hL:vL)-lo)/2);
    }
    if(root<0)throw std::invalid_argument("guide layer reuse: missing root");
    for(auto p:pins) {
      auto it=ids.find(xy(p));
      if(it==ids.end() || p[2]<lo || p[2]>hi || p[2]%2)
        throw std::invalid_argument("guide layer reuse: pin outside tree/die");
      auto& n=nodes[it->second];const int k=(p[2]-lo)/2;
      n.pin_lo=std::min(n.pin_lo,k);n.pin_hi=std::max(n.pin_hi,k);
    }
    std::vector<int> order{root};
    for(size_t i=0;i<order.size();++i)
      for(int c:nodes[order[i]].children)order.push_back(c);
    if(order.size()!=nodes.size())throw std::invalid_argument("guide layer reuse: disconnected tree");
    for(auto it=order.rbegin();it!=order.rend();++it) {
      auto& n=nodes[*it];
      for(int a=0;a<nlayer;++a)for(int b=a;b<nlayer;++b) {
        if(n.pin_hi>=0 && (a>n.pin_lo || b<n.pin_hi))continue;
        int cost=b-a;
        for(int c:n.children) {
          int best=inf;
          for(int k=a;k<=b;++k)
            if(nodes[c].allowed&(1u<<k))best=std::min(best,nodes[c].cost[k]);
          if(best==inf){cost=inf;break;}
          cost+=best;
        }
        for(int k=a;k<=b;++k)if(cost<n.cost[k]) {
          n.cost[k]=cost;n.span[k]={a,b};
        }
      }
    }
    int root_state=int(std::min_element(nodes[root].cost.begin(),nodes[root].cost.end())-nodes[root].cost.begin());
    if(nodes[root].cost[root_state]==inf)throw std::invalid_argument("guide layer reuse: no assignment");
    std::vector<int> state(nodes.size(),-1);state[root]=root_state;
    std::vector<Box> out;
    for(int u:order) {
      const auto& n=nodes[u];const auto [a,b]=n.span[state[u]];
      append(out,stack(n.at,lo+2*a,lo+2*b));
      for(int c:n.children) {
        int best=-1;
        for(int k=a;k<=b;++k)if(nodes[c].allowed&(1u<<k))
          if(best<0 || nodes[c].cost[k]<nodes[c].cost[best])best=k;
        if(best<0)throw std::logic_error("guide layer reuse: lost assignment");
        state[c]=best;
        const auto q=nodes[c].at;
        out.push_back({lo+2*best,std::min(n.at[0],q[0]),std::min(n.at[1],q[1]),
                      std::max(n.at[0],q[0]),std::max(n.at[1],q[1])});
      }
    }
    return out;
  }
};
} // namespace f3dgr::guide_post
