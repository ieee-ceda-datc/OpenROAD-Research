// One subprocess routes one die. The parent flow owns the physical HBTs,
// including exact DBU coordinates and one-to-one reconciliation after DRT.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

#include "integration.hpp"

namespace {
using f3dgr::embedded::Problem;

void require(bool condition, const std::string& message)
{
  if (!condition) {
    throw std::runtime_error(message);
  }
}

struct Subnet {
  std::string name;
  int engine_id;  // -1 for local stacks handled by the guide writer.
};

// Different physical pin layers can collapse to the same routing node (M1
// and M2). F3DGR expects each materialized tree to have an edge. Classify
// local nets before routing, using every legal AP, including fixed HBT APs.
bool localStack(const f3dgr::embedded::Net& net)
{
  const auto& anchors = std::min_element(
      net.terminals.begin(), net.terminals.end(), [](const auto& a, const auto& b) {
        return a.access_points.size() < b.access_points.size();
      })->access_points;
  const auto common_cell = [&](const auto& cell) {
    return std::all_of(net.terminals.begin(), net.terminals.end(), [&](const auto& term) {
      return std::any_of(term.access_points.begin(), term.access_points.end(),
                         [&](const auto& ap) { return ap.x == cell.x && ap.y == cell.y; });
    });
  };
  return std::any_of(anchors.begin(), anchors.end(), common_cell);
}

Problem readProblem(std::istream& in, std::vector<Subnet>& order)
{
  Problem p;
  int layers, nets;
  std::string magic;
  in >> magic >> p.db_units_per_micron >> p.x_grids >> p.y_grids >> layers >> nets;
  require(in && magic == "PIN3D_F3DGR_V1" && p.db_units_per_micron > 0
              && p.x_grids >= 2 && p.y_grids >= 2 && layers >= 3 && nets >= 0,
          "Invalid Pin3D header");
  const auto cells = static_cast<long long>(p.x_grids) * p.y_grids;
  require(cells <= std::numeric_limits<int>::max() / layers, "Grid index overflow");

  p.x_edge_lengths.resize(p.x_grids - 1);
  p.y_edge_lengths.resize(p.y_grids - 1);
  for (auto* lengths : {&p.x_edge_lengths, &p.y_edge_lengths}) {
    long long span = 0;
    for (int& length : *lengths) {
      in >> length;
      require(in && length > 0, "Invalid GCell center distance");
      span += length;
    }
    require(span < std::numeric_limits<int>::max(), "Grid span overflow");
  }

  // F3DGR requires its 3D resource database even for an isolated tier.
  // Exposing exactly one tier gives the search no HBT edges to borrow.
  auto& cfg = p.three_d;
  cfg.enabled = true;
  cfg.num_tiers = 1;
  cfg.layer_to_tier.assign(layers, 0);
  cfg.layer_to_die.assign(layers, 0);
  cfg.is_hbt_entry_layer.assign(layers, false);
  cfg.allowed_tier_transition = {{true}};
  cfg.transition_penalty = {{0.0f}};
  p.layers.resize(layers);
  std::unordered_set<std::string> layer_names;
  for (auto& l : p.layers) {
    in >> l.name >> l.direction >> l.width_dbu >> l.spacing_dbu >> l.minimum_length
       >> l.resistance_per_square >> l.capacitance_per_square_distance;
    require(in && layer_names.insert(l.name).second && (l.direction == 0 || l.direction == 1)
                && l.width_dbu > 0 && l.spacing_dbu >= 0 && l.minimum_length >= 0
                && l.resistance_per_square >= 0 && l.capacitance_per_square_distance >= 0,
            "Invalid metal layer " + l.name);
    l.width = static_cast<double>(l.width_dbu) / p.db_units_per_micron;
    l.capacity.resize(cells);
    for (double& cap : l.capacity) {
      in >> cap;
      require(in && cap >= 0 && std::isfinite(cap), "Invalid routing capacity");
    }
  }

  std::unordered_set<std::string> net_names;
  order.reserve(nets);
  p.nets.reserve(nets);
  for (int n = 0; n < nets; ++n) {
    f3dgr::embedded::Net net;
    int pins;
    in >> net.name >> pins;
    require(in && pins >= 2 && net_names.insert(net.name).second,
            "Invalid subnet " + net.name);
    net.input_die = 0;
    net.terminals.resize(pins);
    for (int i = 0; i < pins; ++i) {
      auto& term = net.terminals[i];
      term.name = net.name + "/p" + std::to_string(i);
      term.is_driver = i == 0;
      term.preferred_access_point = 0;
      int count;
      in >> count;
      require(in && count > 0, "No access point for " + term.name);
      term.access_points.resize(count);
      for (auto& point : term.access_points) {
        in >> point.layer >> point.x >> point.y;
        require(in && point.layer >= 0 && point.layer < layers && point.x >= 0
                    && point.x < p.x_grids && point.y >= 0 && point.y < p.y_grids,
                "Invalid access point for " + term.name);
      }
    }
    if (localStack(net)) {
      order.push_back({net.name, -1});
    } else {
      order.push_back({net.name, static_cast<int>(p.nets.size())});
      p.nets.push_back(std::move(net));
    }
  }
  std::string trailing;
  require(!(in >> trailing), "Trailing data in Pin3D input");
  return p;
}

void writeSolution(std::ostream& out, const Problem& p, const std::vector<Subnet>& order,
                   const f3dgr::api::Solution& solution)
{
  using namespace f3dgr::api;
  require(solution.existing_hbt_moves.empty(), "F3DGR attempted to relocate a fixed HBT");
  std::vector<const SubNetSolution*> routes(p.nets.size());
  for (const auto& net : solution.nets) {
    const int id = net.original_net_id;
    require(id >= 0 && id < static_cast<int>(routes.size()) && !routes[id]
                && net.original_net_name == p.nets[id].name,
            "Unknown, renamed, or repeated net " + net.original_net_name);
    require(net.sharing_mode == SharingMode::SameDie && net.hbts.empty()
                && net.subnets.size() == 1 && net.subnets.front().role == SubNetRole::Original
                && net.subnets.front().die == 0,
            "Unexpected cross-die route on " + net.original_net_name);
    routes[id] = &net.subnets.front();
  }
  out << "PIN3D_ROUTES_V1 " << order.size() << '\n';
  for (const auto& net : order) {
    if (net.engine_id < 0) {
      out << net.name << " 0\n";
      continue;
    }
    const auto* route = routes[net.engine_id];
    require(route && !route->segments.empty(), "Missing routed subnet " + net.name);
    out << net.name << ' ' << route->segments.size() << '\n';
    for (const auto& edge : route->segments) {
      const auto& a = edge.begin;
      const auto& b = edge.end;
      for (const auto* point : {&a, &b}) {
        require(point->layer >= 1 && point->layer <= static_cast<int>(p.layers.size())
                    && point->x >= 0 && point->x < p.x_grids
                    && point->y >= 0 && point->y < p.y_grids,
                "Out-of-bounds route on " + net.name);
      }
      require((a.layer != b.layer) + (a.x != b.x) + (a.y != b.y) <= 1,
              "Non-Manhattan route on " + net.name);
      // The typed output uses one-based OpenROAD levels. The Pin3D exchange
      // format uses the same zero-based layer numbers for input and output.
      out << a.layer - 1 << ' ' << a.x << ' ' << a.y << ' '
          << b.layer - 1 << ' ' << b.x << ' ' << b.y << '\n';
    }
  }
}

}  // namespace

int main(int argc, char** argv)
{
  try {
    require(argc == 5, "Usage: pin3d_f3dgr INPUT OUTPUT FLUTE_DIR THREADS");
    std::ifstream input(argv[1]);
    require(input.good(), "Cannot open input file");
    std::vector<Subnet> order;
    auto problem = readProblem(input, order);
    f3dgr::embedded::RunOptions options;
    options.flute_lut_directory = argv[3];
    for (const auto* lut : {"/POWV9.dat", "/POST9.dat"}) {
      require(std::ifstream(options.flute_lut_directory + lut).good(),
              "FLUTE files missing from " + options.flute_lut_directory);
    }
    options.max_threads = std::stoi(argv[4]);
    require(options.max_threads >= 1 && options.max_threads <= 32,
            "F3DGR expects 1 to 32 threads");
    f3dgr::api::Solution solution;
    if (!problem.nets.empty()) {
      solution = f3dgr::embedded::run(problem, options);
    }
    std::ofstream output(argv[2]);
    output.exceptions(std::ios::badbit | std::ios::failbit);
    writeSolution(output, problem, order, solution);
    output.close();
    std::cout << "PIN3D_F3DGR_COMPLETE nets=" << order.size()
              << " routed=" << problem.nets.size()
              << " local=" << order.size() - problem.nets.size() << '\n';
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "pin3d_f3dgr: " << e.what() << '\n';
    return 1;
  }
}
