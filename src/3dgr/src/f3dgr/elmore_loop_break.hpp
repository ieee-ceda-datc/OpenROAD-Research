#pragma once

// Exact weighted-Elmore loop breaking (materials/timing_driven/
// V2_MATH_MODELS.md, model B).
//
// Given one net's connected physical route graph and its driver root, choose a
// spanning tree, prune pin-less dangling branches, and minimize
//
//   F = R_d * C_T * W + sum_e R_e * (c_e / 2 + C_down(e)) * W_down(e).
//
// Only deletions are made, so wirelength and every resource's usage can only
// fall.  Immutable edges (HBTs) are never deleted.  For a single cycle every
// spanning tree is one exchange away from any other, so the result is the
// exact optimum; with several cycles it is a 1-exchange local optimum reached
// by a strictly decreasing, therefore terminating, local search.  Each
// candidate is scored by evaluating the whole tree, never by summing frozen
// per-edge prices.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>
#include "elmore_cycle_summary.hpp"
#ifdef _OPENMP
#include <omp.h>
#endif

namespace f3dgr {
namespace elmore_loop_break {

struct Node {
    double cap = 0.0;       // lumped pin/via capacitance at the node
    double weight = 0.0;    // sink criticality weight w_k
    bool terminal = false;  // pin, access point or HBT anchor: never pruned
};

struct Edge {
    int a = -1;
    int b = -1;
    double r = 0.0;  // total resistance of the edge
    double c = 0.0;  // total capacitance of the edge (pi model)
    bool immutable = false;
};

struct Problem {
    std::vector<Node> nodes;
    std::vector<Edge> edges;
    int root = -1;
    double driver_r = 0.0;
    std::size_t max_rounds = 64;
    double relative_tolerance = 1e-12;
};

enum class Status : unsigned char {
    Ok = 0,
    InvalidInput,
    Disconnected,
    ImmutableCycle,
};

struct Result {
    Status status = Status::InvalidInput;
    std::vector<char> keep;  // per input edge, after pruning
    double initial_objective = std::numeric_limits<double>::quiet_NaN();
    double objective = std::numeric_limits<double>::quiet_NaN();
    std::size_t exchanges = 0;
    std::size_t pruned_edges = 0;
    std::size_t cycle_rank = 0;
    std::size_t candidate_evaluations = 0;
    std::size_t parallel_batches = 0;
    std::size_t certified_candidates = 0;
};

// Execution policy only: every candidate is evaluated with the same traversal
// and floating-point operations. Tasks borrow the caller's existing OpenMP
// team; no nested teams or background worker threads are created.
struct Execution {
    bool parallel = true;
    std::size_t min_nodes = 2048;
    std::size_t min_node_candidates = 1048576;
    std::size_t min_candidates_per_task = 8;
    bool cycle_summary = false;
    bool check_cycle_summary = false;
    std::size_t summary_min_nodes = 2048;
    std::size_t summary_min_candidates = 64;
};

namespace detail {

inline bool validProblem(const Problem& problem) {
    const int n = static_cast<int>(problem.nodes.size());
    if (n == 0 || problem.root < 0 || problem.root >= n) return false;
    if (!std::isfinite(problem.driver_r) || problem.driver_r < 0.0)
        return false;
    for (const Node& node : problem.nodes)
        if (!std::isfinite(node.cap) || node.cap < 0.0 ||
            !std::isfinite(node.weight) || node.weight < 0.0)
            return false;
    for (const Edge& edge : problem.edges)
        if (edge.a < 0 || edge.a >= n || edge.b < 0 || edge.b >= n ||
            edge.a == edge.b || !std::isfinite(edge.r) || edge.r < 0.0 ||
            !std::isfinite(edge.c) || edge.c < 0.0)
            return false;
    return true;
}

struct Dsu {
    std::vector<int> parent;
    explicit Dsu(std::size_t size) : parent(size) {
        std::iota(parent.begin(), parent.end(), 0);
    }
    int find(int x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    }
    bool unite(int x, int y) {
        x = find(x);
        y = find(y);
        if (x == y) return false;
        parent[y] = x;
        return true;
    }
};

// Drop non-terminal leaves (other than the root) whose only kept edge is
// mutable, repeatedly.  Removing such a branch removes capacitance and no
// sink, so it can only lower F.
inline std::size_t prune(const Problem& problem, std::vector<char>& keep) {
    const std::size_t n = problem.nodes.size();
    std::vector<int> degree(n, 0);
    std::vector<std::vector<int>> incident(n);
    for (std::size_t e = 0; e < problem.edges.size(); ++e) {
        if (!keep[e]) continue;
        ++degree[problem.edges[e].a];
        ++degree[problem.edges[e].b];
        incident[problem.edges[e].a].push_back(static_cast<int>(e));
        incident[problem.edges[e].b].push_back(static_cast<int>(e));
    }
    std::vector<int> stack;
    for (std::size_t v = 0; v < n; ++v)
        if (degree[v] == 1) stack.push_back(static_cast<int>(v));
    std::size_t pruned = 0;
    while (!stack.empty()) {
        const int v = stack.back();
        stack.pop_back();
        if (degree[v] != 1 || v == problem.root ||
            problem.nodes[v].terminal)
            continue;
        int sole = -1;
        for (int e : incident[v])
            if (keep[e]) sole = e;
        if (sole < 0 || problem.edges[sole].immutable) continue;
        keep[sole] = 0;
        ++pruned;
        const int other = problem.edges[sole].a == v ? problem.edges[sole].b
                                                     : problem.edges[sole].a;
        degree[v] = 0;
        if (--degree[other] == 1) stack.push_back(other);
    }
    return pruned;
}

// Weighted Elmore objective of the kept edges viewed as a tree rooted at the
// driver.  Returns NaN when the kept edges are not a tree spanning the root
// and every terminal.
inline double objective(const Problem& problem,
                        const std::vector<char>& keep) {
    const std::size_t n = problem.nodes.size();
    std::vector<std::vector<int>> incident(n);
    for (std::size_t e = 0; e < problem.edges.size(); ++e) {
        if (!keep[e]) continue;
        incident[problem.edges[e].a].push_back(static_cast<int>(e));
        incident[problem.edges[e].b].push_back(static_cast<int>(e));
    }
    std::vector<int> parent_edge(n, -2);
    std::vector<int> order;
    order.reserve(n);
    parent_edge[problem.root] = -1;
    order.push_back(problem.root);
    for (std::size_t head = 0; head < order.size(); ++head) {
        const int v = order[head];
        for (int e : incident[v]) {
            if (e == parent_edge[v]) continue;
            const int w =
                problem.edges[e].a == v ? problem.edges[e].b
                                        : problem.edges[e].a;
            if (parent_edge[w] != -2)
                return std::numeric_limits<double>::quiet_NaN();
            parent_edge[w] = e;
            order.push_back(w);
        }
    }
    std::size_t kept_edges = 0;
    for (char k : keep) kept_edges += k ? 1 : 0;
    if (kept_edges + 1 != order.size())
        return std::numeric_limits<double>::quiet_NaN();
    for (std::size_t v = 0; v < n; ++v)
        if (problem.nodes[v].terminal && parent_edge[v] == -2)
            return std::numeric_limits<double>::quiet_NaN();

    std::vector<double> cap(n, 0.0);
    std::vector<double> weight(n, 0.0);
    double total = 0.0;
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const int v = *it;
        cap[v] += problem.nodes[v].cap;
        weight[v] += problem.nodes[v].weight;
        const int e = parent_edge[v];
        if (e < 0) continue;
        const Edge& edge = problem.edges[e];
        total += edge.r * (edge.c / 2.0 + cap[v]) * weight[v];
        const int up = edge.a == v ? edge.b : edge.a;
        cap[up] += cap[v] + edge.c;
        weight[up] += weight[v];
    }
    return total + problem.driver_r * cap[problem.root] *
                       weight[problem.root];
}

inline double prunedObjective(const Problem& problem,
                              std::vector<char> keep) {
    prune(problem, keep);
    return objective(problem, keep);
}

// Edges on the unique tree path between a and b.
inline std::vector<int> treePath(const Problem& problem,
                                 const std::vector<char>& tree, int a,
                                 int b) {
    const std::size_t n = problem.nodes.size();
    std::vector<std::vector<int>> incident(n);
    for (std::size_t e = 0; e < problem.edges.size(); ++e) {
        if (!tree[e]) continue;
        incident[problem.edges[e].a].push_back(static_cast<int>(e));
        incident[problem.edges[e].b].push_back(static_cast<int>(e));
    }
    std::vector<int> via(n, -2);
    std::vector<int> queue{a};
    via[a] = -1;
    for (std::size_t head = 0; head < queue.size() && via[b] == -2; ++head) {
        const int v = queue[head];
        for (int e : incident[v]) {
            const int w = problem.edges[e].a == v ? problem.edges[e].b
                                                  : problem.edges[e].a;
            if (via[w] != -2) continue;
            via[w] = e;
            queue.push_back(w);
        }
    }
    std::vector<int> path;
    if (via[b] == -2) return path;
    for (int v = b; v != a;) {
        const int e = via[v];
        path.push_back(e);
        v = problem.edges[e].a == v ? problem.edges[e].b : problem.edges[e].a;
    }
    return path;
}

// The graph and electrical inputs are fixed during exchange search. Store
// compact traversal and electrical images once and
// reuse scratch arrays for each candidate. Filtering by keep preserves input
// edge order, hence the reference BFS and floating-point accumulation order.
class ExchangeWorkspace {
    const Problem& p;
    // Keep the traversal endpoint beside its edge id. The immutable graph is
    // visited for every exchange, so decode each endpoint once, not per walk.
    struct Incident { int edge, other; };
    std::vector<int> offsets, degree, parent, upstream, order;
    std::vector<Incident> incident;
    struct NodeElectrical { double cap, weight; };
    struct EdgeElectrical { double r, c; };
    std::vector<NodeElectrical> node_electrical;
    std::vector<EdgeElectrical> edge_electrical;
    std::vector<unsigned char> terminal, immutable;
    // C and W are read/written together for both a node and its parent.
    std::vector<NodeElectrical> accumulated;
    std::vector<char> keep;
public:
    explicit ExchangeWorkspace(const Problem& problem) : p(problem),
        offsets(p.nodes.size()+1,0), degree(p.nodes.size()),
        parent(p.nodes.size()), upstream(p.nodes.size()),
        accumulated(p.nodes.size()) {
        node_electrical.reserve(p.nodes.size());terminal.reserve(p.nodes.size());
        for(const auto& node:p.nodes) {
            node_electrical.push_back({node.cap,node.weight});
            terminal.push_back(node.terminal);
        }
        edge_electrical.reserve(p.edges.size());immutable.reserve(p.edges.size());
        for(const auto& edge:p.edges) {
            edge_electrical.push_back({edge.r,edge.c});
            immutable.push_back(edge.immutable);
        }
        for (const auto& e:p.edges) { ++offsets[e.a+1]; ++offsets[e.b+1]; }
        std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
        incident.resize(offsets.back()); auto next=offsets;
        for (int e=0;e<int(p.edges.size());++e) {
            const auto& edge=p.edges[e];
            incident[next[edge.a]++]={e,edge.b};
            incident[next[edge.b]++]={e,edge.a};
        }
        order.reserve(p.nodes.size());
    }
    double evaluate(const std::vector<char>& tree, int add=-1, int drop=-1) {
        keep=tree;
        if (add>=0) keep[add]=1;
        if (drop>=0) keep[drop]=0;
        std::fill(parent.begin(),parent.end(),-2);order.clear();
        parent[p.root]=-1;order.push_back(p.root);
        for (size_t head=0;head<order.size();++head) {
            const int v=order[head];
            // Count children while recording the same BFS tree. This replaces
            // the later whole-tree degree pass; it changes only integer data.
            degree[v]=0;
            for (int j=offsets[v];j<offsets[v+1];++j) {
                const auto arc=incident[j];
                const int e=arc.edge; if (!keep[e] || e==parent[v]) continue;
                const int u=arc.other;
                if (parent[u]!=-2) return std::numeric_limits<double>::quiet_NaN();
                parent[u]=e;upstream[u]=v;order.push_back(u);++degree[v];
            }
        }
        size_t count=0;for (char k:keep) count+=k?1:0;
        if (count+1!=order.size()) return std::numeric_limits<double>::quiet_NaN();
        for (int v=0;v<int(p.nodes.size());++v)
            if (terminal[v] && parent[v]==-2) return std::numeric_limits<double>::quiet_NaN();
        // An exchange preserves the connected spanning tree. If called on a
        // disconnected graph, retain the reference pruning semantics.
        if(order.size()!=p.nodes.size())return prunedObjective(p,keep);
        std::fill(accumulated.begin(),accumulated.end(),NodeElectrical{0.0,0.0});
        double total=0.0;
        for (auto it=order.rbegin();it!=order.rend();++it) {
            const int v=*it;const int e=parent[v];
            // Leaf pruning and the postorder electrical reduction commute:
            // a removable leaf contributes no C/W to its parent. Surviving
            // nodes retain their original relative BFS order bit for bit.
            if(e>=0 && degree[v]==0 && !terminal[v] && !immutable[e]) {
                --degree[upstream[v]];continue;
            }
            auto& value=accumulated[v];
            value.cap+=node_electrical[v].cap;value.weight+=node_electrical[v].weight;
            if(e<0) continue;
            const auto& edge=edge_electrical[e];
            total+=edge.r*(edge.c/2.0+value.cap)*value.weight;
            const int up=upstream[v];
            accumulated[up].cap+=value.cap+edge.c;accumulated[up].weight+=value.weight;
        }
        return total+p.driver_r*accumulated[p.root].cap*accumulated[p.root].weight;
    }
    std::vector<int> path(const std::vector<char>& tree,int a,int b) {
        std::fill(parent.begin(),parent.end(),-2);order.clear();order.push_back(a);parent[a]=-1;
        for (size_t head=0;head<order.size() && parent[b]==-2;++head) {
            const int v=order[head];
            for (int j=offsets[v];j<offsets[v+1];++j) {
                const auto arc=incident[j];
                const int e=arc.edge;if(!tree[e]) continue;
                const int u=arc.other;
                if(parent[u]!=-2)continue;
                parent[u]=e;upstream[u]=v;order.push_back(u);
            }
        }
        std::vector<int> result;if(parent[b]==-2)return result;
        for(int v=b;v!=a;v=upstream[v])result.push_back(parent[v]);
        return result;
    }
};

}  // namespace detail

inline Result breakLoops(const Problem& problem, const Execution& execution = {}) {
    Result result;
    if (!detail::validProblem(problem)) return result;
    const std::size_t n = problem.nodes.size();
    const std::size_t m = problem.edges.size();

    // Initial spanning tree: every immutable edge first, then mutable edges
    // in input order (Kruskal with immutable edges contracted).
    std::vector<char> tree(m, 0);
    detail::Dsu dsu(n);
    for (std::size_t e = 0; e < m; ++e) {
        if (!problem.edges[e].immutable) continue;
        if (!dsu.unite(problem.edges[e].a, problem.edges[e].b)) {
            result.status = Status::ImmutableCycle;
            return result;
        }
        tree[e] = 1;
    }
    for (std::size_t e = 0; e < m; ++e)
        if (!problem.edges[e].immutable &&
            dsu.unite(problem.edges[e].a, problem.edges[e].b))
            tree[e] = 1;
    std::size_t components = 0;
    for (std::size_t v = 0; v < n; ++v)
        if (dsu.find(static_cast<int>(v)) == static_cast<int>(v))
            ++components;
    if (components != 1) {
        result.status = Status::Disconnected;
        return result;
    }
    result.cycle_rank = m - (n - 1);

    detail::ExchangeWorkspace workspace(problem);
    double current = workspace.evaluate(tree);
    if (!std::isfinite(current)) return result;
    result.initial_objective = current;

    // One workspace per task lane, reused across all exchanges of this net.
    // A taskgroup joins every reader before the next ordered tree mutation.
    std::vector<std::unique_ptr<detail::ExchangeWorkspace>> workers;
    std::vector<int> candidates;
    std::vector<double> values;
    std::vector<std::exception_ptr> errors;
#ifdef _OPENMP
    const int team_size = execution.parallel && omp_in_parallel()
        ? omp_get_num_threads() : 1;
#else
    (void)execution;
    const int team_size = 1;
#endif

    for (std::size_t round = 0; round < problem.max_rounds; ++round) {
        bool improved = false;
        for (std::size_t f = 0; f < m; ++f) {
            if (tree[f] || problem.edges[f].immutable) continue;
            const std::vector<int> path = workspace.path(
                tree, problem.edges[f].a, problem.edges[f].b);
            int best = -1;
            double best_value = current;
            candidates.clear();
            for (int g : path)
                if (!problem.edges[g].immutable) candidates.push_back(g);
            result.candidate_evaluations += candidates.size();
            std::unique_ptr<detail::CycleSummary<Problem>> summary;
            if (execution.cycle_summary && n >= execution.summary_min_nodes &&
                candidates.size() >= execution.summary_min_candidates) {
                summary = std::make_unique<detail::CycleSummary<Problem>>(
                    problem, tree, static_cast<int>(f), path);
                if (!summary->valid()) summary.reset();
            }
            long double candidate_upper = current;
            if (summary)
                for (int g : candidates)
                    candidate_upper = std::min(candidate_upper, summary->upperBound(g));
            std::size_t lanes = 1;
            if (!summary && team_size > 1 && n >= execution.min_nodes &&
                candidates.size() >= (execution.min_node_candidates + n - 1) / n)
                lanes = std::max<std::size_t>(1, std::min<std::size_t>(
                    team_size, candidates.size() /
                    std::max<std::size_t>(1, execution.min_candidates_per_task)));
            if (lanes > 1) {
                ++result.parallel_batches;
                workers.resize(std::max(workers.size(), lanes));
                values.resize(candidates.size());
                errors.assign(lanes, {});
#ifdef _OPENMP
                #pragma omp taskgroup
                {
                    for (std::size_t lane = 0; lane < lanes; ++lane) {
                        #pragma omp task firstprivate(lane, lanes, f) shared(workers, errors, values, candidates, tree, problem)
                        {
                            // No exception may escape an OpenMP task. Rethrow
                            // on the caller after every task has released its
                            // references to the current tree and candidate list.
                            try {
                                if (!workers[lane]) workers[lane] =
                                    std::make_unique<detail::ExchangeWorkspace>(problem);
                                const std::size_t begin = candidates.size() * lane / lanes;
                                const std::size_t end = candidates.size() * (lane + 1) / lanes;
                                for (std::size_t k = begin; k < end; ++k)
                                    values[k] = workers[lane]->evaluate(
                                        tree, static_cast<int>(f), candidates[k]);
                            } catch (...) { errors[lane] = std::current_exception(); }
                        }
                    }
                }
#endif
                for (const auto& error : errors) if (error) std::rethrow_exception(error);
            }
            // Original strict comparison and path order, including ties.
            for (std::size_t k = 0; k < candidates.size(); ++k) {
                const int g = candidates[k];
                if (summary) {
                    const long double lower = summary->lowerBound(g);
                    if (execution.check_cycle_summary) {
                        const double exact = workspace.evaluate(tree, static_cast<int>(f), g);
                        if (!std::isfinite(exact) || lower > exact ||
                            summary->upperBound(g) < exact)
                            throw std::runtime_error("RC cycle summary failed its reference lower-bound check");
                    }
                    // Strict comparison against the best certified upper
                    // bound preserves equal-score winners in original order.
                    if (lower > candidate_upper || lower >= best_value) {
                        ++result.certified_candidates;
                        continue;
                    }
                }
                const double value = lanes > 1 ? values[k]
                    : workspace.evaluate(tree, static_cast<int>(f), g);
                if (std::isfinite(value) && value < best_value) {
                    best_value = value;
                    best = g;
                }
            }
            const double slack =
                problem.relative_tolerance * std::max(1.0, std::abs(current));
            if (best >= 0 && best_value < current - slack) {
                tree[f] = 1;
                tree[best] = 0;
                current = best_value;
                ++result.exchanges;
                improved = true;
            }
        }
        if (!improved) break;
    }

    result.keep = tree;
    result.pruned_edges = detail::prune(problem, result.keep);
    result.objective = detail::objective(problem, result.keep);
    result.status = std::isfinite(result.objective) ? Status::Ok
                                                    : Status::InvalidInput;
    return result;
}

}  // namespace elmore_loop_break
}  // namespace f3dgr
