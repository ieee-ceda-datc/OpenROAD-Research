#pragma once
// MYGR_CRIT_PATHLEN=1 (default off: on()==false, nothing here runs; needs MYGR_CRIT_REALLEN=1, whose kept set is the net filter).
// Driver-to-sink path Elmore of a critical net as a search cost, in real um, with position on the path carried in the search label.
// Derivation: runs/mls/exp/notes/investigate/inv-10301010-51_crit_pathlen.md.
//
// One connection u -> t, weight w = sum of sink weights below it [ps of loss per ps of Elmore], C_t [fF] below t, a0 = driver + Q at u
// [ps/fF], arcs e = 1..n in path order with r [ohm/um], c [fF/um], L [um]; R_seg(e) = R of arcs and vias before e inside the connection.
//   D = sum_e { c L a0 + k w ( r L (c L/2 + C_t) + c L R_seg(e) ) } + sum_vias k w R_via C_t            k = 1e-3 ps/(ohm fF)
// D [ps] is the weighted Elmore of the connection exactly: the cross term r_f L_f c_e L_e of f before e is charged at e through R_seg, not
// at f through C_down, because at e the search knows what is upstream and does not know what is downstream. J adds timing_um_per_ps * D.
// For a connection grown from a tree point u the label starts with R_seg = R(u) from the root and the seed cost seedPs(), so seed + arcs is the
// exact rise of the partial tree's loss (PartialRc::loss, tests/crit_path_len_test.cpp): a sink cannot look cheap by joining a deep point.
// searchPrice(Ref) cannot hold this term: DieLocalSparseMaze bakes arc costs at graph build and its labels hold a cost only. So the graph
// is built with timing zero (conn_audit_notiming) and via_um turns, and RootedSearch adds the term from the label.
#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <queue>
#include <string>
#include <tuple>
#include <vector>
#include "crit_real_len.hpp"
#include "route_rc_tree.hpp"

namespace f3dgr::crit_path_len {

inline bool on() {
    static const bool v=[]{const char* e=std::getenv("MYGR_CRIT_PATHLEN");return e && std::atoi(e)!=0;}();
    return v && crit_real_len::reallen();
}
// Whole-net search: at most this many sinks, heaviest first, get their own rooted phase, one full search each; the rest join in one
// persistent phase with w=0. [U] guessed for run time on a 700-pin net, not fitted.
inline int sinkTopK() {
    static const int n=[]{const char* e=std::getenv("MYGR_CRIT_PATHLEN_TOPK");return e && *e ? std::max(1,std::atoi(e)) : 8;}();
    return n;
}
// Cap on the timing term per um of wire [um of J per um]. [U] guessed: stops one arc from dwarfing the congestion sum in double
// precision on p_top ~ 1.2e4 nets (ledger row C); at the cap the search is length-led, J still accepts or rejects.
inline double capPerUm() {
    static const double c=[]{const char* e=std::getenv("MYGR_CRIT_PATHLEN_CAP");return e && *e ? std::max(0.0,std::atof(e)) : 1000.0;}();
    return c;
}
// Largest wire growth of one route, after/before - 1, accepted by the caller. [U] guessed from replay PD 0.25 +5..+11% and A5 +8% (inv-1030-tree_pd).
inline double maxWireGrowth() {
    static const double g=[]{const char* e=std::getenv("MYGR_CRIT_PATHLEN_WIRE");return e && *e ? std::max(0.0,std::atof(e)) : 0.10;}();
    return g;
}
// [M] CP2, Y3 fit on row T, flat per direction, m2-m8; m15/m16 not fitted (CP8). R_via is one via per H/V turn, a lower bound on a stack.
constexpr double kRhOhmPerUm=2.54, kRvOhmPerUm=1.5, kRviaOhm=4.93;

inline std::atomic<unsigned long long>& netsPriced() {static std::atomic<unsigned long long> a{0};return a;}
inline std::atomic<unsigned long long>& connsPriced() {static std::atomic<unsigned long long> a{0};return a;}
inline std::atomic<unsigned long long>& treesFound() {static std::atomic<unsigned long long> a{0};return a;}
inline std::atomic<unsigned long long>& treesAccepted() {static std::atomic<unsigned long long> a{0};return a;}
inline std::atomic<unsigned long long>& connsFound() {static std::atomic<unsigned long long> a{0};return a;}
inline std::atomic<unsigned long long>& capHits() {static std::atomic<unsigned long long> a{0};return a;}

struct WireRc {double r_ohm_per_um=0.0, c_ff_per_um=0.0;};

// Marginal dT/dL [ps/um] of wire at one point: r C_down + c R_up, weighted, plus the cap's reach upstream of the connection.
inline double marginalPsPerUm(double w,double a_ps_per_ff,const WireRc& e,double r_up_ohm,double c_down_ff) {
    return a_ps_per_ff*e.c_ff_per_um+timing::kPsPerOhmFf*w*(e.r_ohm_per_um*c_down_ff+e.c_ff_per_um*r_up_ohm);
}
// One wire arc of the sum D above [ps].
inline double arcPs(double w,double a_ps_per_ff,const WireRc& e,double len_um,double c_t_ff,double r_seg_ohm) {
    const double rl=e.r_ohm_per_um*len_um,cl=e.c_ff_per_um*len_um;
    return a_ps_per_ff*cl+timing::kPsPerOhmFf*w*(rl*(0.5*cl+c_t_ff)+cl*r_seg_ohm);
}
// One via of the sum D [ps]; the wire after it sees r_via through R_seg.
inline double viaPs(double w,double r_via_ohm,double c_t_ff) {return timing::kPsPerOhmFf*w*r_via_ohm*c_t_ff;}

struct SearchRc {
    double lambda_um_per_ps=0.0;  // timingUm(id) = timing_um_per_ps = 1/rho
    double w=0.0, c_t_ff=0.0, r_via_ohm=kRviaOhm, cap_per_um=1000.0;
    WireRc h, v;                  // orientation 0 moves in x, 1 in y
};
struct Label {double cost=0.0, a=0.0, r_seg=0.0, c_seg=0.0, timing_um=0.0; int state=-1, parent=-1, seed=-1;};

// The tree grown so far: R(n) from the root [ohm], T(n) Elmore at n [ps], Q(n) = q_root + k sum_s w_s R_common(s,n) [ps/fF], price of a fF at n.
// Parents come before children. solve() is O(nodes) and uses the C and W attached so far.
struct PartialRc {
    struct Node {int parent=-1;double r=0.0,c=0.0,pin_c=0.0,w=0.0,C=0.0,W=0.0,R=0.0,T=0.0,Q=0.0;};
    std::vector<Node> n;double q_root=0.0;
    explicit PartialRc(double q) :n(1),q_root(q) {}
    int add(int parent,double r_ohm,double c_ff) {Node x;x.parent=parent;x.r=r_ohm;x.c=c_ff;n.push_back(x);return (int)n.size()-1;}
    void load(int i,double c_ff,double w) {n[i].pin_c+=c_ff;n[i].w+=w;}
    void solve() {
        for(auto& x:n) {x.C=x.pin_c;x.W=x.w;}
        for(int i=(int)n.size()-1;i>0;--i) {auto& p=n[n[i].parent];p.C+=n[i].C+n[i].c;p.W+=n[i].W;}
        n[0].R=0.0;n[0].T=0.0;n[0].Q=q_root;
        for(std::size_t i=1;i<n.size();++i) {
            auto& x=n[i];const auto& p=n[x.parent];
            x.R=p.R+x.r;x.T=p.T+timing::kPsPerOhmFf*x.r*(0.5*x.c+x.C);x.Q=p.Q+timing::kPsPerOhmFf*x.r*x.W;
        }
    }
    double loss() const {double l=q_root*n[0].C;for(const auto& x:n) l+=x.w*x.T;return l;}
};
// Rise of the loss from joining a sink (w, c_t) at node u, before any wire [ps].
inline double seedPs(const PartialRc::Node& u,double w,double c_t_ff) {
    return w*u.T+timing::kPsPerOhmFf*w*u.R*c_t_ff+u.Q*c_t_ff;
}
// Hot net families of the log, -1 = none: 0 _07279_, 1 _07283_, 2 _07289_, 3 _06713_, 4 ar[4]..ar[11]. Names are prefixes so split parts count.
constexpr int kFamilies=5;
inline const char* familyName(int f) {
    static const char* const names[kFamilies]={"_07279_","_07283_","_07289_","_06713_","ar[4-11]"};
    return names[f];
}
inline int hotFamily(const std::string& name) {
    for(int f=0;f<4;++f) if(name.compare(0,7,familyName(f))==0) return f;
    for(std::size_t at=name.find("ar");at!=std::string::npos;at=name.find("ar",at+1)) {
        if(at>0 && (std::isalnum((unsigned char)name[at-1]) || name[at-1]=='_')) continue;
        std::size_t i=at+2;
        if(i<name.size() && name[i]=='\\') ++i;
        if(i>=name.size() || name[i]!='[') continue;
        const int v=std::atoi(name.c_str()+i+1);
        if(v>=4 && v<=11) return 4;
    }
    return -1;
}

// Dijkstra on a built sparse graph: one label per state, as route(). Cost is path dependent, so a label kept for lower cost may carry
// more R than a dropped one: the result is a good path, not the proven best. Costs stay non-negative. J in the caller is the judge.
// add() keeps the queue, like the multi-source growth of route(); ArcUm(state_from,state_to) gives real um of a wire arc.
template<class Graph,class ArcUm>
class RootedSearch {
    struct Entry {
        double cost; int state, label;
        bool operator>(const Entry& o) const {return std::tie(cost,state,label)>std::tie(o.cost,o.state,o.label);}
    };
    const Graph& g_; SearchRc p_; ArcUm um_;
    std::vector<double> minimum_;
    std::priority_queue<Entry,std::vector<Entry>,std::greater<Entry>> queue_;
    std::vector<Label> labels_;
    static constexpr double kEps=1.0e-9;
    void insert(const Label& l) {
        if(l.state<0 || l.state>=(int)minimum_.size() || !std::isfinite(l.cost) || l.cost>=minimum_[l.state]-kEps) return;
        minimum_[l.state]=l.cost;labels_.push_back(l);queue_.push({l.cost,l.state,(int)labels_.size()-1});
    }
  public:
    RootedSearch(const Graph& g,const SearchRc& p,ArcUm um)
        :g_(g),p_(p),um_(um),minimum_(g.planeSize()*2,std::numeric_limits<double>::infinity()) {}
    const std::vector<Label>& labels() const {return labels_;}
    // Seed labels have parent -1 and name the tree node they grew from.
    void add(int state,double cost,double a,double r_seg,int seed) {
        Label l;l.cost=cost;l.a=a;l.r_seg=r_seg;l.state=state;l.seed=seed;insert(l);
    }
    // Next label on a state with goal[state]!=0, or -1.
    int next(const std::vector<char>& goal) {
        const int plane=g_.planeSize();
        while(!queue_.empty()) {
            const Entry top=queue_.top();queue_.pop();
            const Label cur=labels_[top.label];
            if(top.cost>minimum_[top.state]+kEps) continue;
            if(goal[top.state]) return top.label;
            g_.forEachArc(top.state,[&](const auto& arc) {
                if(!std::isfinite(arc.cost)) return;
                if(cur.parent>=0 && labels_[cur.parent].state==arc.to) return;
                Label n=cur;n.state=arc.to;n.parent=top.label;
                double extra;
                if(arc.to%plane==top.state%plane) {   // turn: same point, other orientation
                    extra=p_.lambda_um_per_ps*viaPs(p_.w,p_.r_via_ohm,p_.c_t_ff);
                    n.r_seg+=p_.r_via_ohm;
                } else {
                    const WireRc& e=top.state<plane?p_.h:p_.v;
                    const double len=um_(top.state,arc.to);
                    extra=p_.lambda_um_per_ps*arcPs(p_.w,cur.a,e,len,p_.c_t_ff,cur.r_seg);
                    if(extra>p_.cap_per_um*len) {extra=p_.cap_per_um*len;capHits().fetch_add(1,std::memory_order_relaxed);}
                    n.r_seg+=e.r_ohm_per_um*len;n.c_seg+=e.c_ff_per_um*len;
                }
                n.timing_um+=extra;
                n.cost=cur.cost+arc.cost+extra;
                insert(n);
            });
        }
        return -1;
    }
};

}  // namespace f3dgr::crit_path_len
