#pragma once

#include "guide_refinement_keep.hpp"
#include "passive_rc_network.hpp"

namespace f3dgr::guide_post {

struct PassiveGuideSide {
    std::vector<Box> boxes;
    BlockPins pins;
    std::vector<double> pin_weight;
};

struct PassiveGuideProjection {
    timing::PassiveRcTree whole;
    std::vector<double> whole_weight;
    std::vector<BlockPins> pins;
    std::vector<ElectricalObjective> objective;
};

struct PassiveGuideEndpointTree {
    timing::RouteRcTree tree;
    std::vector<std::string> names;
};

// Derive the timing tree from the guide geometry that will be handed to DRT.
// Start from the published boxes each time: prepare/select is not assumed
// idempotent. This is the same bounded topology proxy used by trunk replay,
// not an exact prediction of detailed routing. All real terminals and the
// committed HBT contacts remain present, with their original identities.
inline std::vector<Box> passiveGuideReplayBoxes(const PassiveGuideSide& side) {
    const int die=std::any_of(side.boxes.begin(),side.boxes.end(),
                             [](const Box& box){return box.L<=20;})?0:1;
    const auto [lo,hi]=dieRange(die);
    const auto replay_pins=pinsForGuideReplay(side.pins);
    Pins contacts;
    contacts.reserve(replay_pins.size());
    for(const auto& pin:replay_pins) contacts.push_back(pin.cells);
    std::vector<Box> retained;
    if(!kept_rects(side.boxes,contacts,lo,hi,retained,true))
        throw std::invalid_argument("passive guides: unreachable pin");
    // Extra access rectangles belong to the published candidate, before
    // replay. Adding them again here can reintroduce paths just pruned by
    // selection, including terminal-shortened shortcuts.
    return coalesce(retained);
}

// The timing anchor addresses real logical pins. HBT contacts stay inside
// the RC graph (including their pi capacitance), but are not cell endpoints.
inline PassiveGuideEndpointTree passiveGuideEndpointTree(
        const PassiveGuideProjection& projection) {
    const auto& whole=projection.whole;
    if (whole.pins.size()!=whole.tree.pin_node.size() ||
        whole.boundary.size()!=whole.pins.size())
        throw std::invalid_argument("passive guide endpoint: pin arrays");
    PassiveGuideEndpointTree out{whole.tree,{}};
    out.tree.pin_node.clear();
    out.tree.driver_pin=-1;
    for (int p=0;p<int(whole.pins.size());++p) {
        if (whole.boundary[p]) continue;
        const auto pin=whole.pins[p];
        if (pin.net<0 || pin.net>=int(projection.pins.size()) || pin.terminal<0 ||
            pin.terminal>=int(projection.pins[pin.net].names.size()))
            throw std::invalid_argument("passive guide endpoint: pin identity");
        if (p==whole.tree.driver_pin) out.tree.driver_pin=out.names.size();
        out.names.push_back(projection.pins[pin.net].names[pin.terminal]);
        out.tree.pin_node.push_back(whole.tree.pin_node[p]);
    }
    if (out.tree.driver_pin<0)
        throw std::invalid_argument("passive guide endpoint: missing real source");
    return out;
}

// Members and bonds must come from actual committed net/ITerm connectivity.
// Prepare once per family state, then evaluate each candidate with one local
// guide traversal. Rebuild after any accepted member change before preparing
// the next member. No ODB, serialization, mutable global state or STA calls.
inline PassiveGuideProjection projectPassiveGuides(
        const std::vector<PassiveGuideSide>& sides,
        const std::vector<timing::PassiveRcBond>& bonds,
        int source_side, int source_pin, double source_price_ps_per_ff,
        const Rc& rc, bool replay_guides = false) {
    auto require = [](bool ok, const char* message) {
        if (!ok) throw std::invalid_argument(message);
    };
    require(!sides.empty() && bonds.size()+1 == sides.size(),
            "passive guides: member/bond count");
    const int count = int(sides.size());
    require(source_side >= 0 && source_side < count && source_pin >= 0 &&
            source_pin < int(sides[source_side].pins.pins.size()),
            "passive guides: source identity");
    require(std::isfinite(source_price_ps_per_ff) && source_price_ps_per_ff >= 0,
            "passive guides: source price");
    std::vector<std::vector<std::pair<int,int>>> adjacency(count);
    std::vector<std::vector<unsigned char>> connected(count);
    for (int i=0; i<count; ++i) {
        const auto& side=sides[i];
        require(side.pins.hbt.size()==side.pins.pins.size() &&
                side.pin_weight.size()==side.pins.pins.size(),
                "passive guides: pin identity");
        connected[i].resize(side.pins.pins.size(),0);
        for (int p=0; p<int(side.pins.pins.size()); ++p) {
            require(std::isfinite(side.pins.pins[p].cap) && side.pins.pins[p].cap >= 0,
                    "passive guides: pin capacitance");
            require(std::isfinite(side.pin_weight[p]) && side.pin_weight[p] >= 0 &&
                    (!side.pins.hbt[p] || side.pin_weight[p]==0),
                    "passive guides: endpoint weight");
        }
    }
    require(!sides[source_side].pins.hbt[source_pin] &&
            sides[source_side].pin_weight[source_pin]==0,
            "passive guides: source must be a real unweighted driver");
    for (int i=0; i<int(bonds.size()); ++i) {
        const auto& b=bonds[i];
        require(b.net_a>=0 && b.net_a<count && b.net_b>=0 && b.net_b<count &&
                b.net_a!=b.net_b && b.terminal_a>=0 && b.terminal_b>=0 &&
                b.terminal_a<int(connected[b.net_a].size()) &&
                b.terminal_b<int(connected[b.net_b].size()),
                "passive guides: bond identity");
        require(sides[b.net_a].pins.hbt[b.terminal_a] &&
                sides[b.net_b].pins.hbt[b.terminal_b] &&
                !connected[b.net_a][b.terminal_a] && !connected[b.net_b][b.terminal_b],
                "passive guides: duplicate/non-HBT bond");
        connected[b.net_a][b.terminal_a]=connected[b.net_b][b.terminal_b]=1;
        adjacency[b.net_a].push_back({b.net_b,i});
        adjacency[b.net_b].push_back({b.net_a,i});
    }
    for (int i=0; i<count; ++i)
        for (int p=0; p<int(connected[i].size()); ++p)
            require(bool(connected[i][p])==sides[i].pins.hbt[p],
                    "passive guides: unconnected boundary");
    // Orient the SIDE graph first. BFS inside each guide must begin at its
    // actual electrical entry, never a placeholder's Liberty output label.
    std::vector<int> entry(count,-1), parent(count,-1), order{source_side};
    entry[source_side]=source_pin;
    for (int k=0; k<int(order.size()); ++k) {
        const int side=order[k];
        for (auto [next,bond] : adjacency[side]) {
            if (next==parent[side]) continue;
            require(entry[next]<0,"passive guides: cyclic side graph");
            const auto& b=bonds[bond];
            entry[next]=next==b.net_a?b.terminal_a:b.terminal_b;
            parent[next]=side; order.push_back(next);
        }
    }
    require(order.size()==sides.size(),"passive guides: disconnected side graph");
    std::vector<timing::RouteRcTree> trees(count);
    std::vector<timing::PassiveRcSide> inputs;
    inputs.reserve(count);
    for (int i=0; i<count; ++i) {
        const auto& side=sides[i];
        const auto replay_boxes=replay_guides?passiveGuideReplayBoxes(side):std::vector<Box>{};
        const auto replay_pins=replay_guides?pinsForGuideReplay(side.pins):std::vector<Pin>{};
        Pins contacts;
        if(replay_guides) {
            contacts.reserve(replay_pins.size());
            for(const auto& pin:replay_pins) contacts.push_back(pin.cells);
        } else contacts=pinLists(side.pins);
        elmore(replay_guides?replay_boxes:side.boxes,contacts,pinCaps(side.pins),entry[i],rc,nullptr,&trees[i],true);
        require(!trees[i].nodes.empty() &&
                trees[i].pin_node.size()==side.pins.pins.size() &&
                std::all_of(trees[i].pin_node.begin(),trees[i].pin_node.end(),
                            [](int node){return node>=0;}),
                "passive guides: unreachable pin");
        timing::PassiveRcSide input;
        input.net=i; input.tree=&trees[i]; input.pin_cap_ff=pinCaps(side.pins);
        input.terminal.resize(side.pins.pins.size());
        std::iota(input.terminal.begin(),input.terminal.end(),0);
        for (int p=0;p<int(side.pins.hbt.size());++p)
            if (side.pins.hbt[p]) input.boundary_terminals.push_back(p);
        inputs.push_back(std::move(input));
    }
    PassiveGuideProjection out;
    out.whole=timing::joinPassiveRcTrees(inputs,bonds,source_side,source_pin);
    out.whole_weight.reserve(out.whole.pins.size());
    for (const auto& pin:out.whole.pins)
        out.whole_weight.push_back(sides[pin.net].pin_weight[pin.terminal]);
    for (int i=0;i<count;++i) {
        const auto projected=timing::projectPassiveRcSide(
            out.whole,i,out.whole_weight,source_price_ps_per_ff);
        BlockPins pins=sides[i].pins;
        pins.root=entry[i];
        ElectricalObjective objective;
        objective.driver_price_ps_per_ff=projected.driver_price_ps_per_ff;
        objective.pin_weight.resize(pins.pins.size());
        for (int p=0;p<int(projected.terminal.size());++p) {
            const int terminal=projected.terminal[p];
            pins.pins[terminal].cap=(pins.hbt[terminal]?0.0:pins.pins[terminal].cap)
                                  +projected.boundary_cap_ff[p];
            objective.pin_weight[terminal]=projected.pin_weight[p];
        }
        require(projected.entry_terminal==entry[i],"passive guides: entry changed");
        out.pins.push_back(std::move(pins));
        out.objective.push_back(std::move(objective));
    }
    return out;
}

} // namespace f3dgr::guide_post
