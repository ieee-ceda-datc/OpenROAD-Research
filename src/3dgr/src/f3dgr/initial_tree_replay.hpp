#pragma once

// Opt-in, single ordinary-net electrical replay for tree research. Save the
// exact frozen source model and pin identities so candidate experiments need
// neither another full GRT nor a substituted linear driver model.
#include "coreflow_initial_tree.hpp"
#include <fstream>
#include <iomanip>

namespace f3dgr::td {
struct InitialTreeReplay {
    embedded::Problem problem;
    std::vector<timing::InitialNetTiming> input;
    InitialTreeTechnology technology;
    std::vector<InitialTree> candidates;
    std::vector<double> expected_loss, expected_wire;
    int driver_terminal = -1;
    double alpha = 0, timing_um_per_ps = 0;

    InitialTreeScore score(const InitialTree& tree) const {
        return technology.scoreResolved(problem,input,{0},{tree},{},0,driver_terminal,{});
    }
};

namespace initial_replay_detail {
template<class T> void write(std::ostream& out,const std::vector<T>& values) {
    out<<values.size(); for (const auto& value:values) out<<' '<<value; out<<'\n';
}
template<class T> void read(std::istream& in,std::vector<T>& values) {
    std::size_t size=0; in>>size;
    if (!in || size>10000000) throw std::runtime_error("invalid initial replay vector size");
    values.resize(size); for (auto& value:values) in>>value;
}
}

inline bool writeInitialTreeReplay(const std::string& path,
        const InitialTreeContext& context,const InitialTreeCandidatePool& pool) {
    const auto& record=pool.work.record;
    if (record.nets.size()!=1 || pool.candidates.empty() ||
        !pool.candidates.front().proposal.sites.empty()) return false;
    const int net=record.nets.front();
    const auto& logical=context.problem.nets.at(net);
    for (const auto& terminal:logical.terminals)
        if (terminal.is_hbt_boundary) return false;
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot open initial electrical replay output");
    out<<std::setprecision(17)<<"INITIAL_TREE_REPLAY_1\n"<<std::quoted(logical.name)<<'\n'
       <<record.driver_terminal<<' '<<record.alpha<<' '<<pool.timing_um_per_ps<<'\n';
    using initial_replay_detail::write;
    const auto& tech=context.technology; const auto& rc=tech.rc;
    write(out,context.problem.three_d.layer_to_die);
    write(out,rc.x_center_um); write(out,rc.y_center_um);
    write(out,rc.via_r_ohm); write(out,rc.via_c_ff);
    out<<rc.hbt_r_ohm<<' '<<rc.hbt_c_ff<<' '<<rc.layers.size()<<'\n';
    for (const auto& layer:rc.layers)
        out<<layer.r_ohm_per_um<<' '<<layer.c_ff_per_um<<' '<<layer.die<<'\n';
    out<<tech.layer.size()<<'\n';
    for (const auto& [die,layers]:tech.layer) out<<die<<' '<<layers[0]<<' '<<layers[1]<<'\n';
    out<<logical.terminals.size()<<'\n';
    for (const auto& terminal:logical.terminals) {
        const auto& ap=terminal.access_points.at(std::max(0,terminal.preferred_access_point));
        out<<std::quoted(terminal.name)<<' '<<terminal.is_driver<<' '<<ap.layer<<' '<<ap.x<<' '<<ap.y<<'\n';
    }
    const auto& timing=context.input.at(net);
    write(out,timing.cap_ff); write(out,timing.sink_weight);
    out<<timing.driver_load_price<<' '<<timing.driver_slew_price<<' '<<timing.driver_ceff<<' '<<timing.driver_arcs.size()<<'\n';
    for (const auto& arc:timing.driver_arcs) {
        out<<arc.delay_adjoint<<' '<<arc.transitions.size()<<'\n';
        for (const auto& curve:arc.transitions) {
            out<<curve.input_rf<<' '<<curve.output_rf<<' '<<curve.input_slew_ps<<' '<<curve.ok<<'\n';
            write(out,curve.cap_ff); write(out,curve.delay_ps); write(out,curve.slew_ps);
        }
    }
    out<<pool.candidates.size()<<'\n';
    for (const auto& candidate:pool.candidates) {
        const auto& tree=candidate.trees.at(0);
        out<<candidate.score.loss<<' '<<candidate.score.wire<<' '<<tree.nodes.size()<<' '<<tree.edges.size()<<'\n';
        for (const auto& xy:tree.nodes) out<<xy[0]<<' '<<xy[1]<<'\n';
        for (const auto& [u,v]:tree.edges) out<<u<<' '<<v<<'\n';
    }
    if (!out) throw std::runtime_error("failed to write initial electrical replay");
    return true;
}

inline InitialTreeReplay readInitialTreeReplay(const std::string& path) {
    std::ifstream in(path); std::string magic; in>>magic;
    if (magic!="INITIAL_TREE_REPLAY_1") throw std::runtime_error("invalid initial electrical replay header");
    InitialTreeReplay r; r.problem.nets.resize(1); r.input.resize(1);
    auto& logical=r.problem.nets.front(); auto& timing=r.input.front();
    in>>std::quoted(logical.name)>>r.driver_terminal>>r.alpha>>r.timing_um_per_ps;
    using initial_replay_detail::read;
    auto& tech=r.technology; auto& rc=tech.rc;
    read(in,r.problem.three_d.layer_to_die);
    read(in,rc.x_center_um); read(in,rc.y_center_um);
    read(in,rc.via_r_ohm); read(in,rc.via_c_ff);
    std::size_t count=0; in>>rc.hbt_r_ohm>>rc.hbt_c_ff>>count;
    rc.layers.resize(count);
    for (auto& layer:rc.layers) in>>layer.r_ohm_per_um>>layer.c_ff_per_um>>layer.die;
    in>>count;
    for (std::size_t i=0;i<count;++i) { int die,a,b; in>>die>>a>>b; tech.layer[die]={a,b}; }
    in>>count; logical.terminals.resize(count);
    for (auto& terminal:logical.terminals) {
        embedded::AccessPoint ap;
        in>>std::quoted(terminal.name)>>terminal.is_driver>>ap.layer>>ap.x>>ap.y;
        terminal.access_points={ap}; terminal.preferred_access_point=0;
    }
    read(in,timing.cap_ff); read(in,timing.sink_weight);
    in>>timing.driver_load_price>>timing.driver_slew_price>>timing.driver_ceff>>count;
    timing.driver_arcs.resize(count);
    for (auto& arc:timing.driver_arcs) {
        in>>arc.delay_adjoint>>count; arc.transitions.resize(count);
        for (auto& curve:arc.transitions) {
            in>>curve.input_rf>>curve.output_rf>>curve.input_slew_ps>>curve.ok;
            read(in,curve.cap_ff); read(in,curve.delay_ps); read(in,curve.slew_ps);
        }
    }
    in>>count; r.candidates.resize(count); r.expected_loss.resize(count); r.expected_wire.resize(count);
    for (std::size_t i=0;i<count;++i) {
        auto& tree=r.candidates[i]; std::size_t nodes,edges;
        in>>r.expected_loss[i]>>r.expected_wire[i]>>nodes>>edges;
        tree.nodes.resize(nodes); tree.edges.resize(edges);
        for (auto& xy:tree.nodes) in>>xy[0]>>xy[1];
        for (auto& [u,v]:tree.edges) in>>u>>v;
    }
    if (!in) throw std::runtime_error("truncated initial electrical replay");
    return r;
}
} // namespace f3dgr::td
