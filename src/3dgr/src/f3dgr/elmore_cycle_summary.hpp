#pragma once
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <vector>

// Fundamental-cycle summaries. Every arithmetic interval encloses the exact
// real-number weighted Elmore objective. lowerBound additionally encloses the
// reference double evaluator's rounding error; it is only a rejection proof.
// Surviving comparisons still use ExchangeWorkspace in the original order.
namespace f3dgr::elmore_loop_break::detail {
struct RcInterval {
  long double lo=0,hi=0;
  RcInterval()=default;
  RcInterval(long double v):lo(v),hi(v){}
  RcInterval(long double l,long double h):lo(l),hi(h){}
  static long double down(long double v){return std::nextafter(v,-std::numeric_limits<long double>::infinity());}
  static long double up(long double v){return std::nextafter(v,std::numeric_limits<long double>::infinity());}
  friend RcInterval operator+(RcInterval a,RcInterval b){
    if(b.lo==0&&b.hi==0)return a;
    if(a.lo==0&&a.hi==0)return b;
    return {down(a.lo+b.lo),up(a.hi+b.hi)};
  }
  friend RcInterval operator-(RcInterval a,RcInterval b){return {down(a.lo-b.hi),up(a.hi-b.lo)};}
  friend RcInterval operator*(RcInterval a,RcInterval b){
    if((a.lo==0&&a.hi==0)||(b.lo==0&&b.hi==0))return {};
    if(a.lo>=0&&b.lo>=0)return {down(a.lo*b.lo),up(a.hi*b.hi)};
    const long double v[]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};
    return {down(*std::min_element(v,v+4)),up(*std::max_element(v,v+4))};
  }
  RcInterval& operator+=(RcInterval b){return *this=*this+b;}
};
template<class Problem> class CycleSummary {
  struct Branch { RcInterval c,w,f; int children=0; };
  struct Prefix { RcInterval c,w,f,r,rw,rc,rcw; int end=0; };
  const Problem& p;
  std::vector<int> cycle_edge,cycle_node,edge_position;
  std::vector<Prefix> left,right;
  int attach=0;
  RcInterval f0,a0,b0,r0; long double reference_factor=0,reference_upper=0;
  bool good=false;
  template<class Edge> static int other(const Edge& e,int v){return e.a==v?e.b:e.a;}
  static RcInterval armF(const Prefix& v) {
    return v.f+v.r*v.c*v.w-v.rw*v.c-v.rc*v.w+v.rcw;
  }
public:
  CycleSummary(const Problem& problem,const std::vector<char>& tree,int add,
               const std::vector<int>& path):p(problem) {
#ifdef __FAST_MATH__
    return; // Reassociation is incompatible with a rounding certificate.
#endif
    if(p.nodes.size()+p.edges.size()>1048576 ||
       !std::numeric_limits<double>::is_iec559 ||
       std::numeric_limits<long double>::radix!=2 ||
       std::numeric_limits<long double>::digits<std::numeric_limits<double>::digits)return;
    const int n=p.nodes.size(),m=p.edges.size();
    if(add<0||add>=m||tree.size()!=p.edges.size()||tree[add])return;
    // These bounds exclude overflow/underflow in every nonzero reference
    // operation (three electrical factors, at most 2^20 summed inputs).
    // Unusual ranges and rounding modes use the original evaluator.
    if(n<1 || std::fegetround()!=FE_TONEAREST)return;
    const auto safe=[](double x){return std::isfinite(x) && x>=0 &&
      (x==0 || (x>=0x1p-200 && x<=0x1p200));};
    if(!safe(p.driver_r))return;
    for(const auto& v:p.nodes)if(!safe(v.cap)||!safe(v.weight))return;
    for(const auto& e:p.edges)if(!safe(e.r)||!safe(e.c))return;
    cycle_edge=path;
    if(cycle_edge.empty())return;
    cycle_node.push_back(p.edges[add].b);
    for(int e:cycle_edge)cycle_node.push_back(other(p.edges[e],cycle_node.back()));
    cycle_edge.push_back(add);
    const int len=cycle_edge.size();
    edge_position.assign(m,-1);
    std::vector<int> node_position(n,-1);
    for(int k=0;k<len;++k){edge_position[cycle_edge[k]]=k;node_position[cycle_node[k]]=k;}
    std::vector<std::vector<int>> off(n);
    for(int e=0;e<m;++e)if(tree[e]&&edge_position[e]<0) {
      off[p.edges[e].a].push_back(e);off[p.edges[e].b].push_back(e);
    }
    // The component containing the actual root has exactly one cycle vertex.
    std::vector<int> parent(n,-2),up(n,-1),order{p.root};parent[p.root]=-1;
    int attachment=-1;
    for(std::size_t i=0;i<order.size();++i) {
      const int v=order[i];
      if(node_position[v]>=0){if(attachment>=0)return;attachment=v;}
      for(int e:off[v])if(e!=parent[v]) {
        const int w=other(p.edges[e],v);if(parent[w]!=-2)return;
        parent[w]=e;up[w]=v;order.push_back(w);
      }
    }
    if(attachment<0)return;
    attach=node_position[attachment];
    for(int v:cycle_node)if(v!=attachment){parent[v]=-1;order.push_back(v);}
    const std::size_t seeds_end=order.size();
    // Root component was already traversed. Only new cycle roots seed the rest.
    for(std::size_t i=seeds_end-(len-1);i<order.size();++i) {
      const int v=order[i];
      for(int e:off[v])if(e!=parent[v]) {
        const int w=other(p.edges[e],v);if(parent[w]!=-2)return;
        parent[w]=e;up[w]=v;order.push_back(w);
      }
    }
    if(order.size()!=p.nodes.size())return;
    std::vector<Branch> val(n);
    for(int v:order)if(parent[v]>=0)++val[up[v]].children;
    for(auto i=order.rbegin();i!=order.rend();++i) {
      const int v=*i,e=parent[v];
      auto& b=val[v];
      if(e>=0&&v!=attachment&&b.children==0&&!p.nodes[v].terminal&&!p.edges[e].immutable) {
        --val[up[v]].children;continue;
      }
      b.c+=p.nodes[v].cap;b.w+=p.nodes[v].weight;
      if(e>=0) {
        const auto& edge=p.edges[e];auto& dest=val[up[v]];
        dest.c+=b.c+edge.c;dest.w+=b.w;
        dest.f+=b.f+static_cast<long double>(edge.r)*(edge.c/2.0L+b.c)*b.w;
      }
    }
    // If the entire cycle has no protected branch, pruning can continue from
    // its attachment into the root component; leave that case to the reference.
    bool protected_cycle=false;
    for(int k=0;k<len;++k) {
      if(k!=attach&&(p.nodes[cycle_node[k]].terminal||val[cycle_node[k]].children))protected_cycle=true;
      protected_cycle|=p.edges[cycle_edge[k]].immutable;
    }
    if(!protected_cycle)return;
    const auto& root=val[p.root];
    f0=root.f+static_cast<long double>(p.driver_r)*root.c*root.w;
    a0=p.driver_r*root.c;b0=p.driver_r*root.w;r0=p.driver_r;
    for(int v=attachment;parent[v]>=0;v=up[v]) {
      const auto& e=p.edges[parent[v]];
      r0+=e.r;a0+=e.r*(e.c/2.0L+val[v].c);b0+=e.r*val[v].w;
    }
    auto build_arm=[&](int direction,std::vector<Prefix>& seq) {
      seq.resize(len);
      for(int t=1;t<len;++t) {
        const int prev=(attach+direction*(t-1)+len)%len;
        const int next=(attach+direction*t+len)%len;
        const int edge=direction>0?cycle_edge[prev]:cycle_edge[next];
        const auto& e=p.edges[edge];const int node=cycle_node[next];
        const auto& b=val[node];const auto& before=seq[t-1];
        auto& now=seq[t];now=before;
        now.c+=b.c+e.c;now.w+=b.w;now.f+=b.f;now.r+=e.r;
        now.rw+=e.r*before.w;
        now.rc+=e.r*(before.c+e.c/2.0L);
        now.rcw+=e.r*(before.c+e.c/2.0L)*before.w;
        if(p.nodes[node].terminal||b.children>0||e.immutable)now.end=t;
      }
    };
    build_arm(1,left);build_arm(-1,right);
    // Positive double reductions require fewer than 8*n+32 rounded
    // operations along any monomial. gamma_k with epsilon (twice unit
    // roundoff) conservatively bounds reference error. See the proof note.
    const long double ku=RcInterval::up((8.0L*n+32.0L)*std::numeric_limits<double>::epsilon());
    const long double gamma=RcInterval::up(ku/RcInterval::down(1.0L-ku));
    reference_factor=RcInterval::down(1.0L-gamma);
    reference_upper=RcInterval::up(1.0L+gamma);
    good=reference_factor>0;
  }
  bool valid()const{return good;}
  RcInterval value(int drop)const {
    if(!good||drop<0||drop>=int(edge_position.size())||edge_position[drop]<0||p.edges[drop].immutable)
      return {std::numeric_limits<long double>::quiet_NaN()};
    const int len=cycle_edge.size();
    const int nl=(edge_position[drop]-attach+len)%len,nr=len-1-nl;
    const auto& l=left[left[nl].end];const auto& r=right[right[nr].end];
    const auto c=l.c+r.c,w=l.w+r.w;
    return f0+armF(l)+armF(r)+a0*w+b0*c+r0*c*w;
  }
  long double lowerBound(int drop)const {
    const auto v=value(drop);
    if(!std::isfinite(v.lo)||!std::isfinite(v.hi))
      return -std::numeric_limits<long double>::infinity();
    return v.lo<=0?0:RcInterval::down(v.lo*reference_factor);
  }
  long double upperBound(int drop)const {
    const auto v=value(drop);
    if(!std::isfinite(v.lo)||!std::isfinite(v.hi))
      return std::numeric_limits<long double>::infinity();
    return RcInterval::up(std::max(0.0L,v.hi)*reference_upper);
  }
};
} // namespace f3dgr::elmore_loop_break::detail
