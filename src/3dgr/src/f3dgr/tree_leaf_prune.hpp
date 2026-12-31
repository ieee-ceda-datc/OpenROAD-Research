#pragma once
#include <cstddef>
#include <utility>
#include <vector>

namespace f3dgr {
// Remove the same fixed point as repeatedly erasing an edge incident to an
// unrequired degree-one node. Logical endpoint indices must already be valid.
// Keep every surviving edge in its original order and leave nodes untouched.
// The xor of incident edge IDs identifies the sole edge when degree reaches
// one, so no adjacency lists or repeated whole-tree degree scans are needed.
template<class Tree>
std::size_t pruneNonterminalLeaves(Tree& tree) {
    const std::size_t count=tree.edges.size();
    std::vector<std::size_t> degree(tree.nodes.size(),0),incident(tree.nodes.size(),0);
    std::vector<unsigned char> live(count,1);
    for(std::size_t e=0;e<count;++e) {
        const auto& edge=tree.edges[e];
        ++degree[edge.first];++degree[edge.second];
        incident[edge.first]^=e;incident[edge.second]^=e;
    }
    std::vector<std::size_t> pending;
    pending.reserve(tree.nodes.size());
    for(std::size_t n=0;n<tree.nodes.size();++n)
        if(degree[n]==1 && !tree.nodes[n].required)pending.push_back(n);
    for(std::size_t next=0;next<pending.size();++next) {
        const auto n=pending[next];
        if(degree[n]!=1)continue;
        const auto e=incident[n];const auto& edge=tree.edges[e];
        live[e]=0;
        for(const auto at:{edge.first,edge.second}) {
            --degree[at];incident[at]^=e;
            if(degree[at]==1 && !tree.nodes[at].required)pending.push_back(at);
        }
    }
    std::size_t kept=0;
    for(std::size_t e=0;e<count;++e)if(live[e]) {
        if(kept!=e)tree.edges[kept]=std::move(tree.edges[e]);
        ++kept;
    }
    tree.edges.resize(kept);
    return count-kept;
}
} // namespace f3dgr
