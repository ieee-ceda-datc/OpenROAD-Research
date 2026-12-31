// hbt 模块：候选游标、站点域、资格策略、失败分类和 route 角色 contract。
// 游标管理自身的枚举与检查点；HBT 占用、资源 demand 和路由提交仍由调用方管理。
#include <string>

#ifndef F3DGR_HBT_HEADER_SEEN
#define F3DGR_HBT_HEADER_SEEN
#ifndef F3DGR_HBT_INTERNAL_INCLUDE
#define F3DGR_HBT_EXTERNAL_INCLUDE
#define F3DGR_HBT_NESTED_MODEL
#include "model.hpp"
#undef F3DGR_HBT_NESTED_MODEL
#endif
#endif

#if defined(F3DGR_HBT_FIXED_CONNECTIVITY_PART)
#ifndef F3DGR_HBT_FIXED_CONNECTIVITY_EMITTED
#define F3DGR_HBT_FIXED_CONNECTIVITY_EMITTED
// ---- moved source boundary: hbt/fixed_hbt_connectivity.hpp ----
#include <algorithm>
#include <array>
#include <cctype>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace f3dgr::input {

struct FixedHbtEndpointRef {
    int input_net_index = -1;
    int terminal_index = -1;
    int die = -1;
    std::string pin_name;
    embedded::AccessPoint access;
};

struct FixedHbtConnection {
    std::string instance_name;
    // Ordered BOT, TOP.  This relationship is metadata only: it never merges
    // the two input nets or changes either net's RSMT terminal set.
    std::array<FixedHbtEndpointRef, 2> endpoints;
};

struct FixedHbtConnectivityIndex {
    std::vector<FixedHbtConnection> connections;
    // For connectivity validation and atomic HBT-chain bookkeeping.  Stage-one
    // routing still consumes each input net independently.
    std::vector<std::vector<int>> connection_ids_by_input_net;
};

namespace detail {

inline std::string upperHbtPinName(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(),
                   [](unsigned char ch) {
                       return static_cast<char>(std::toupper(ch));
                   });
    return value;
}

struct PendingFixedHbtEndpoint {
    FixedHbtEndpointRef endpoint;
    std::string role;
};

}  // namespace detail

// Index stable input HBT identities and current positions without changing the input-net
// partition.  Net-name suffixes are irrelevant; the physical dbInst identity
// is the relationship key.
inline FixedHbtConnectivityIndex buildFixedHbtConnectivityIndex(
    const std::vector<embedded::Net>& nets) {
    FixedHbtConnectivityIndex result;
    result.connection_ids_by_input_net.resize(nets.size());
    std::map<std::string, std::vector<detail::PendingFixedHbtEndpoint>>
        endpoints_by_instance;

    for (int net_index = 0; net_index < static_cast<int>(nets.size());
         ++net_index) {
        const auto& net = nets[net_index];
        for (int terminal_index = 0;
             terminal_index < static_cast<int>(net.terminals.size());
             ++terminal_index) {
            const auto& terminal = net.terminals[terminal_index];
            if (!terminal.is_hbt_boundary) continue;
            if (terminal.hbt_instance_name.empty() ||
                terminal.hbt_pin_name.empty() ||
                terminal.access_points.empty()) {
                throw std::invalid_argument(
                    "HBT boundary terminal is missing instance, pin, or access metadata");
            }
            FixedHbtEndpointRef endpoint;
            endpoint.input_net_index = net_index;
            endpoint.terminal_index = terminal_index;
            endpoint.die = net.input_die;
            endpoint.pin_name = terminal.hbt_pin_name;
            const int preferred = terminal.preferred_access_point >= 0 &&
                                          terminal.preferred_access_point <
                                              static_cast<int>(terminal.access_points.size())
                                      ? terminal.preferred_access_point
                                      : 0;
            endpoint.access = terminal.access_points[preferred];
            endpoints_by_instance[terminal.hbt_instance_name].push_back(
                {std::move(endpoint),
                 detail::upperHbtPinName(terminal.hbt_pin_name)});
        }
    }

    for (const auto& [instance, pending] : endpoints_by_instance) {
        if (pending.size() != 2) {
            throw std::invalid_argument(
                "fixed HBT " + instance +
                " must have exactly two boundary endpoints");
        }
        if (pending[0].endpoint.input_net_index ==
            pending[1].endpoint.input_net_index) {
            throw std::invalid_argument(
                "fixed HBT " + instance + " connects one input net to itself");
        }
        const bool bot_top =
            (pending[0].role == "BOT" && pending[1].role == "TOP") ||
            (pending[0].role == "TOP" && pending[1].role == "BOT");
        if (!bot_top) {
            throw std::invalid_argument(
                "fixed HBT " + instance +
                " must expose one BOT and one TOP endpoint");
        }

        FixedHbtConnection connection;
        connection.instance_name = instance;
        for (const auto& item : pending) {
            const int endpoint_index = item.role == "BOT" ? 0 : 1;
            connection.endpoints[endpoint_index] = item.endpoint;
        }
        const int connection_id =
            static_cast<int>(result.connections.size());
        result.connections.push_back(std::move(connection));
        for (const auto& item : pending) {
            result.connection_ids_by_input_net
                [item.endpoint.input_net_index]
                    .push_back(connection_id);
        }
    }
    return result;
}

}  // namespace f3dgr::input

#endif  // F3DGR_HBT_FIXED_CONNECTIVITY_EMITTED
#endif  // F3DGR_HBT_FIXED_CONNECTIVITY_PART

// Cursor definitions are expanded at the original aggregate boundary, before
// validation. Runtime eligibility helpers below retain their later boundary.
#if defined(F3DGR_HBT_CURSORS_PART)
#ifndef F3DGR_HBT_CURSORS_EMITTED
#define F3DGR_HBT_CURSORS_EMITTED
// ---- HBT metal-sharing proposal cursor ----
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <iterator>
#include <memory>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

namespace f3dgr {
namespace metal_sharing {

using StableTrunkId = std::uint64_t;
using StableHbtSiteId = std::uint64_t;
using DieId = std::int32_t;

struct PlacedGridPoint {
    DieId die = -1;
    int layer = -1;
    int x = -1;
    int y = -1;

    friend bool operator<(const PlacedGridPoint& lhs,
                          const PlacedGridPoint& rhs) {
        return std::tie(lhs.die, lhs.layer, lhs.x, lhs.y) <
               std::tie(rhs.die, rhs.layer, rhs.x, rhs.y);
    }
    friend bool operator==(const PlacedGridPoint& lhs,
                           const PlacedGridPoint& rhs) {
        return lhs.die == rhs.die && lhs.layer == rhs.layer &&
               lhs.x == rhs.x && lhs.y == rhs.y;
    }
};

inline bool validPlacedGridPoint(const PlacedGridPoint& point) {
    return point.die >= 0 && point.layer >= 0 &&
           point.x >= 0 && point.y >= 0;
}

// `legal` is evidence supplied by the immutable contest HBT legality table.
// Dynamic demand/cost is intentionally absent from identity.
struct HbtSite {
    StableHbtSiteId stable_site_id = 0;
    PlacedGridPoint route_endpoint;
    PlacedGridPoint borrowed_endpoint;
    bool legal = false;

    friend bool operator<(const HbtSite& lhs, const HbtSite& rhs) {
        return std::tie(lhs.stable_site_id, lhs.route_endpoint,
                        lhs.borrowed_endpoint) <
               std::tie(rhs.stable_site_id, rhs.route_endpoint,
                        rhs.borrowed_endpoint);
    }
    friend bool operator==(const HbtSite& lhs, const HbtSite& rhs) {
        return lhs.stable_site_id == rhs.stable_site_id &&
               lhs.route_endpoint == rhs.route_endpoint &&
               lhs.borrowed_endpoint == rhs.borrowed_endpoint;
    }
};

enum class ScaffoldLegKind : unsigned char {
    PlanarWire = 0,
    OrdinaryVia = 1,
    Hbt = 2,
};

// The complete placed bypass, not merely its bounding box or HBT pair.  Every
// bend and ordinary-via step therefore participates in candidate identity.
struct ScaffoldPlacement {
    std::vector<PlacedGridPoint> vertices;
    std::vector<ScaffoldLegKind> legs;

    friend bool operator<(const ScaffoldPlacement& lhs,
                          const ScaffoldPlacement& rhs) {
        return std::tie(lhs.vertices, lhs.legs) <
               std::tie(rhs.vertices, rhs.legs);
    }
    friend bool operator==(const ScaffoldPlacement& lhs,
                           const ScaffoldPlacement& rhs) {
        return lhs.vertices == rhs.vertices && lhs.legs == rhs.legs;
    }
};

struct MetalSharingProposalBranch {
    std::vector<StableTrunkId> selected_trunk_set;
    DieId target_borrowed_die = -1;
    HbtSite first_hbt_site;
    HbtSite second_hbt_site;
    std::vector<ScaffoldPlacement> scaffold_placements;
};

struct MetalSharingProposalIdentity {
    std::vector<StableTrunkId> selected_trunk_set;
    DieId target_borrowed_die = -1;
    HbtSite first_hbt_site;
    HbtSite second_hbt_site;
    ScaffoldPlacement scaffold_placement;

    friend bool operator<(const MetalSharingProposalIdentity& lhs,
                          const MetalSharingProposalIdentity& rhs) {
        return std::tie(lhs.selected_trunk_set,
                        lhs.target_borrowed_die,
                        lhs.first_hbt_site,
                        lhs.second_hbt_site,
                        lhs.scaffold_placement) <
               std::tie(rhs.selected_trunk_set,
                        rhs.target_borrowed_die,
                        rhs.first_hbt_site,
                        rhs.second_hbt_site,
                        rhs.scaffold_placement);
    }
    friend bool operator==(const MetalSharingProposalIdentity& lhs,
                           const MetalSharingProposalIdentity& rhs) {
        return lhs.selected_trunk_set == rhs.selected_trunk_set &&
               lhs.target_borrowed_die == rhs.target_borrowed_die &&
               lhs.first_hbt_site == rhs.first_hbt_site &&
               lhs.second_hbt_site == rhs.second_hbt_site &&
               lhs.scaffold_placement == rhs.scaffold_placement;
    }
};

enum class ProposalCursorError : unsigned char {
    None = 0,
    InvalidTrunkSet,
    InvalidBorrowedDie,
    InvalidHbtSite,
    DuplicateHbtSite,
    EmptyPlacementFamily,
    InvalidScaffoldPlacement,
    InvalidCheckpoint,
};

namespace detail {

inline bool validHbtSiteForBorrowedDie(
    const HbtSite& site, DieId target_borrowed_die) {
    if (!site.legal || site.stable_site_id == 0 ||
        !validPlacedGridPoint(site.route_endpoint) ||
        !validPlacedGridPoint(site.borrowed_endpoint) ||
        site.route_endpoint.die == site.borrowed_endpoint.die ||
        site.borrowed_endpoint.die != target_borrowed_die)
        return false;
    const long long layer_delta =
        static_cast<long long>(site.route_endpoint.layer) -
        static_cast<long long>(site.borrowed_endpoint.layer);
    return std::llabs(layer_delta) == 1;
}

inline bool samePhysicalHbtSite(const HbtSite& lhs, const HbtSite& rhs) {
    return lhs.stable_site_id == rhs.stable_site_id ||
           (lhs.route_endpoint == rhs.route_endpoint &&
            lhs.borrowed_endpoint == rhs.borrowed_endpoint);
}

inline bool validOrdinaryLeg(const PlacedGridPoint& first,
                             const PlacedGridPoint& second,
                             ScaffoldLegKind kind) {
    if (!validPlacedGridPoint(first) || !validPlacedGridPoint(second) ||
        first == second)
        return false;
    switch (kind) {
    case ScaffoldLegKind::PlanarWire:
        return first.die == second.die && first.layer == second.layer &&
               (first.x == second.x || first.y == second.y);
    case ScaffoldLegKind::OrdinaryVia: {
        const long long layer_delta =
            static_cast<long long>(first.layer) -
            static_cast<long long>(second.layer);
        return first.die == second.die && first.x == second.x &&
               first.y == second.y && std::llabs(layer_delta) == 1;
    }
    case ScaffoldLegKind::Hbt:
        return first.die != second.die;
    }
    return false;
}

inline bool validScaffoldPlacement(
    const ScaffoldPlacement& placement,
    DieId target_borrowed_die,
    const HbtSite& first_site,
    const HbtSite& second_site) {
    if (placement.vertices.size() < 4 ||
        placement.legs.size() + 1 != placement.vertices.size())
        return false;

    const DieId route_die = first_site.route_endpoint.die;
    if (route_die < 0 || route_die == target_borrowed_die ||
        second_site.route_endpoint.die != route_die ||
        placement.vertices.front().die != route_die ||
        placement.vertices.back().die != route_die)
        return false;

    std::vector<std::size_t> hbt_legs;
    for (std::size_t leg = 0; leg < placement.legs.size(); ++leg) {
        const PlacedGridPoint& first = placement.vertices[leg];
        const PlacedGridPoint& second = placement.vertices[leg + 1];
        if (!validOrdinaryLeg(first, second, placement.legs[leg]))
            return false;
        if (first.die != route_die &&
            first.die != target_borrowed_die)
            return false;
        if (second.die != route_die &&
            second.die != target_borrowed_die)
            return false;
        if (placement.legs[leg] == ScaffoldLegKind::Hbt)
            hbt_legs.push_back(leg);
    }
    if (hbt_legs.size() != 2 || hbt_legs[0] >= hbt_legs[1])
        return false;

    const std::size_t first_hbt = hbt_legs[0];
    const std::size_t second_hbt = hbt_legs[1];
    if (!(placement.vertices[first_hbt] == first_site.route_endpoint) ||
        !(placement.vertices[first_hbt + 1] ==
          first_site.borrowed_endpoint) ||
        !(placement.vertices[second_hbt] ==
          second_site.borrowed_endpoint) ||
        !(placement.vertices[second_hbt + 1] ==
          second_site.route_endpoint))
        return false;

    for (std::size_t vertex = 0;
         vertex <= first_hbt; ++vertex)
        if (placement.vertices[vertex].die != route_die) return false;
    for (std::size_t vertex = first_hbt + 1;
         vertex <= second_hbt; ++vertex)
        if (placement.vertices[vertex].die != target_borrowed_die)
            return false;
    for (std::size_t vertex = second_hbt + 1;
         vertex < placement.vertices.size(); ++vertex)
        if (placement.vertices[vertex].die != route_die) return false;
    return true;
}

struct CanonicalBranch {
    std::vector<StableTrunkId> selected_trunk_set;
    DieId target_borrowed_die = -1;
    HbtSite first_hbt_site;
    HbtSite second_hbt_site;
    std::vector<ScaffoldPlacement> scaffold_placements;
};

inline auto branchKey(const CanonicalBranch& branch) {
    return std::tie(branch.selected_trunk_set,
                    branch.target_borrowed_die,
                    branch.first_hbt_site,
                    branch.second_hbt_site);
}

inline bool sameBranchKey(const CanonicalBranch& lhs,
                          const CanonicalBranch& rhs) {
    return branchKey(lhs) == branchKey(rhs);
}

inline bool branchKeyLess(const CanonicalBranch& lhs,
                          const CanonicalBranch& rhs) {
    return branchKey(lhs) < branchKey(rhs);
}

struct CanonicalDomain {
    std::vector<CanonicalBranch> branches;
};

}  // namespace detail

// Cursor contract:
//   * no candidate-count parameter, top-K, or fixed-size batch exists;
//   * every valid placement in every branch is emitted exactly once;
//   * canonical sorting makes emission independent of input order;
//   * a checkpoint owns the immutable domain, so resume cannot bind an index
//     to a different candidate space.
class MetalSharingProposalCursor {
  public:
    class Checkpoint {
      public:
        bool valid() const noexcept {
            return valid_ && domain_ != nullptr;
        }
        std::size_t emittedCount() const noexcept { return emitted_count_; }

      private:
        bool valid_ = false;
        std::shared_ptr<const detail::CanonicalDomain> domain_;
        std::size_t branch_index_ = 0;
        std::size_t placement_index_ = 0;
        std::size_t emitted_count_ = 0;

        friend class MetalSharingProposalCursor;
    };

    MetalSharingProposalCursor() = default;

    explicit MetalSharingProposalCursor(
        std::vector<MetalSharingProposalBranch> input) {
        initialize(std::move(input));
    }

    bool valid() const noexcept {
        return error_ == ProposalCursorError::None && domain_ != nullptr;
    }
    ProposalCursorError error() const noexcept { return error_; }
    std::size_t emittedCount() const noexcept { return emitted_count_; }

    bool exhausted() const noexcept {
        return valid() && branch_index_ >= domain_->branches.size();
    }

    std::optional<MetalSharingProposalIdentity> next() {
        if (!valid() || exhausted()) return std::nullopt;
        const detail::CanonicalBranch& branch =
            domain_->branches[branch_index_];
        if (placement_index_ >= branch.scaffold_placements.size()) {
            error_ = ProposalCursorError::InvalidCheckpoint;
            return std::nullopt;
        }
        MetalSharingProposalIdentity proposal;
        proposal.selected_trunk_set = branch.selected_trunk_set;
        proposal.target_borrowed_die = branch.target_borrowed_die;
        proposal.first_hbt_site = branch.first_hbt_site;
        proposal.second_hbt_site = branch.second_hbt_site;
        proposal.scaffold_placement =
            branch.scaffold_placements[placement_index_];
        advance();
        ++emitted_count_;
        return proposal;
    }

    Checkpoint checkpoint() const {
        Checkpoint state;
        if (!valid()) return state;
        state.valid_ = true;
        state.domain_ = domain_;
        state.branch_index_ = branch_index_;
        state.placement_index_ = placement_index_;
        state.emitted_count_ = emitted_count_;
        return state;
    }

    bool restore(const Checkpoint& state) {
        if (!valid() || !state.valid() ||
            state.domain_.get() != domain_.get() ||
            !positionValid(*domain_, state.branch_index_,
                           state.placement_index_))
            return false;
        branch_index_ = state.branch_index_;
        placement_index_ = state.placement_index_;
        emitted_count_ = state.emitted_count_;
        return true;
    }

    static MetalSharingProposalCursor resume(const Checkpoint& state) {
        MetalSharingProposalCursor cursor;
        if (!state.valid() ||
            !positionValid(*state.domain_, state.branch_index_,
                           state.placement_index_)) {
            cursor.error_ = ProposalCursorError::InvalidCheckpoint;
            return cursor;
        }
        cursor.domain_ = state.domain_;
        cursor.branch_index_ = state.branch_index_;
        cursor.placement_index_ = state.placement_index_;
        cursor.emitted_count_ = state.emitted_count_;
        cursor.error_ = ProposalCursorError::None;
        return cursor;
    }

  private:
    std::shared_ptr<const detail::CanonicalDomain> domain_;
    ProposalCursorError error_ = ProposalCursorError::InvalidCheckpoint;
    std::size_t branch_index_ = 0;
    std::size_t placement_index_ = 0;
    std::size_t emitted_count_ = 0;

    void initialize(std::vector<MetalSharingProposalBranch> input) {
        std::vector<detail::CanonicalBranch> canonical;
        canonical.reserve(input.size());
        for (MetalSharingProposalBranch& raw : input) {
            std::sort(raw.selected_trunk_set.begin(),
                      raw.selected_trunk_set.end());
            raw.selected_trunk_set.erase(
                std::unique(raw.selected_trunk_set.begin(),
                            raw.selected_trunk_set.end()),
                raw.selected_trunk_set.end());
            if (raw.selected_trunk_set.empty() ||
                std::any_of(raw.selected_trunk_set.begin(),
                            raw.selected_trunk_set.end(),
                            [](StableTrunkId id) { return id == 0; })) {
                error_ = ProposalCursorError::InvalidTrunkSet;
                return;
            }
            if (raw.target_borrowed_die < 0) {
                error_ = ProposalCursorError::InvalidBorrowedDie;
                return;
            }
            if (!detail::validHbtSiteForBorrowedDie(
                    raw.first_hbt_site, raw.target_borrowed_die) ||
                !detail::validHbtSiteForBorrowedDie(
                    raw.second_hbt_site, raw.target_borrowed_die) ||
                raw.first_hbt_site.route_endpoint.die !=
                    raw.second_hbt_site.route_endpoint.die) {
                error_ = ProposalCursorError::InvalidHbtSite;
                return;
            }
            if (detail::samePhysicalHbtSite(raw.first_hbt_site,
                                            raw.second_hbt_site) ||
                raw.first_hbt_site.route_endpoint ==
                    raw.second_hbt_site.route_endpoint ||
                raw.first_hbt_site.borrowed_endpoint ==
                    raw.second_hbt_site.borrowed_endpoint) {
                error_ = ProposalCursorError::DuplicateHbtSite;
                return;
            }
            if (raw.scaffold_placements.empty()) {
                error_ = ProposalCursorError::EmptyPlacementFamily;
                return;
            }
            for (const ScaffoldPlacement& placement :
                 raw.scaffold_placements) {
                if (!detail::validScaffoldPlacement(
                        placement, raw.target_borrowed_die,
                        raw.first_hbt_site, raw.second_hbt_site)) {
                    error_ =
                        ProposalCursorError::InvalidScaffoldPlacement;
                    return;
                }
            }
            std::sort(raw.scaffold_placements.begin(),
                      raw.scaffold_placements.end());
            raw.scaffold_placements.erase(
                std::unique(raw.scaffold_placements.begin(),
                            raw.scaffold_placements.end()),
                raw.scaffold_placements.end());
            canonical.push_back(
                {std::move(raw.selected_trunk_set),
                 raw.target_borrowed_die,
                 raw.first_hbt_site,
                 raw.second_hbt_site,
                 std::move(raw.scaffold_placements)});
        }

        std::sort(canonical.begin(), canonical.end(),
                  detail::branchKeyLess);
        std::vector<detail::CanonicalBranch> merged;
        for (detail::CanonicalBranch& branch : canonical) {
            if (merged.empty() ||
                !detail::sameBranchKey(merged.back(), branch)) {
                merged.push_back(std::move(branch));
                continue;
            }
            std::vector<ScaffoldPlacement>& placements =
                merged.back().scaffold_placements;
            placements.insert(
                placements.end(),
                std::make_move_iterator(
                    branch.scaffold_placements.begin()),
                std::make_move_iterator(
                    branch.scaffold_placements.end()));
            std::sort(placements.begin(), placements.end());
            placements.erase(
                std::unique(placements.begin(), placements.end()),
                placements.end());
        }
        auto domain = std::make_shared<detail::CanonicalDomain>();
        domain->branches = std::move(merged);
        domain_ = std::move(domain);
        error_ = ProposalCursorError::None;
    }

    void advance() {
        const detail::CanonicalBranch& branch =
            domain_->branches[branch_index_];
        ++placement_index_;
        if (placement_index_ == branch.scaffold_placements.size()) {
            ++branch_index_;
            placement_index_ = 0;
        }
    }

    static bool positionValid(const detail::CanonicalDomain& domain,
                              std::size_t branch_index,
                              std::size_t placement_index) {
        if (branch_index > domain.branches.size()) return false;
        if (branch_index == domain.branches.size())
            return placement_index == 0;
        return placement_index <
               domain.branches[branch_index].scaffold_placements.size();
    }
};

}  // namespace metal_sharing
}  // namespace f3dgr

// ---- HBT complete directed-pair cursor ----

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace f3dgr {
namespace metal_sharing {

// The two sites have different semantic roles.  Reversing entry and exit is a
// different identity even when it describes the same unordered physical pair;
// a later complete-scaffold authority may prove the two routes equivalent.
// Traversal rank, H3D score, distance, demand, and TOF are deliberately absent.
struct DirectedHbtPairIdentity {
    HbtSite entry_site;
    HbtSite exit_site;

    friend bool operator<(const DirectedHbtPairIdentity& lhs,
                          const DirectedHbtPairIdentity& rhs) {
        return std::tie(lhs.entry_site, lhs.exit_site) <
               std::tie(rhs.entry_site, rhs.exit_site);
    }
    friend bool operator==(const DirectedHbtPairIdentity& lhs,
                           const DirectedHbtPairIdentity& rhs) {
        return lhs.entry_site == rhs.entry_site &&
               lhs.exit_site == rhs.exit_site;
    }
};

// Immutable physical HBT identities are shared by every net that routes over
// the same directed die interface.  Per-net attachment regions own only two
// order permutations; they must not copy thousands of full HbtSite records.
struct CompleteHbtSharedSiteAuthority {
    DieId route_die = -1;
    DieId borrowed_die = -1;
    std::vector<HbtSite> sites;
    // Built once with the immutable physical-site table and shared by every
    // per-net cursor.  Rebuilding this index for each attachment region was a
    // dominant O(scopes * sites * log(sites)) allocation path in Maze.
    std::unordered_map<StableHbtSiteId, std::size_t>
        index_by_stable_site_id;
    // Geometry validation and the permutation-independent directed-pair count
    // belong to the immutable interface authority.  Production cursors reuse
    // this proof instead of rebuilding full HbtSite copies and ordered maps for
    // every net-specific attachment ranking.
    bool structural_domain_validated = false;
    std::uint64_t structurally_legal_pair_count = 0;
    std::size_t maximum_shell = 0;
};

enum class CompleteHbtPairCursorError : unsigned char {
    None = 0,
    InvalidDieDomain,
    InvalidHbtSite,
    DuplicateEntrySite,
    DuplicateExitSite,
    ConflictingStableSiteIdentity,
    DuplicatePhysicalHbtSite,
    PairCountExhausted,
    ShellIndexExhausted,
    AcknowledgeWithoutPeek,
    EnumerationInvariantViolation,
    InvalidCheckpoint,
    InvalidSharedSiteAuthority,
    InvalidSharedSiteOrder,
};

// Public checked primitives make the no-wrap contract independently testable
// without constructing an impossibly large vector fixture.
inline bool checkedHbtPairCountIncrement(std::uint64_t& value) noexcept {
    if (value == std::numeric_limits<std::uint64_t>::max()) return false;
    ++value;
    return true;
}

inline bool checkedHbtPairCountAdd(std::uint64_t lhs,
                                   std::uint64_t rhs,
                                   std::uint64_t& result) noexcept {
    if (rhs > std::numeric_limits<std::uint64_t>::max() - lhs)
        return false;
    result = lhs + rhs;
    return true;
}

inline bool checkedHbtPairCountMultiply(std::uint64_t lhs,
                                        std::uint64_t rhs,
                                        std::uint64_t& result) noexcept {
    if (lhs != 0 &&
        rhs > std::numeric_limits<std::uint64_t>::max() / lhs)
        return false;
    result = lhs * rhs;
    return true;
}

inline bool checkedHbtPairShellAdd(std::size_t lhs,
                                   std::size_t rhs,
                                   std::size_t& result) noexcept {
    if (rhs > std::numeric_limits<std::size_t>::max() - lhs) return false;
    result = lhs + rhs;
    return true;
}

namespace pair_cursor_detail {

struct PhysicalHbtSiteKey {
    PlacedGridPoint route_endpoint;
    PlacedGridPoint borrowed_endpoint;

    friend bool operator<(const PhysicalHbtSiteKey& lhs,
                          const PhysicalHbtSiteKey& rhs) {
        return std::tie(lhs.route_endpoint, lhs.borrowed_endpoint) <
               std::tie(rhs.route_endpoint, rhs.borrowed_endpoint);
    }
};

inline PhysicalHbtSiteKey physicalKey(const HbtSite& site) {
    return {site.route_endpoint, site.borrowed_endpoint};
}

inline bool pairStructurallyLegal(const HbtSite& entry,
                                  const HbtSite& exit) {
    // The same HBT cannot be both ends of a 0-to-2 borrowed scaffold.  Sites
    // sharing either endpoint also fail the existing complete-scaffold
    // structural contract and are not legal directed pairs.
    return !detail::samePhysicalHbtSite(entry, exit) &&
           !(entry.route_endpoint == exit.route_endpoint) &&
           !(entry.borrowed_endpoint == exit.borrowed_endpoint);
}

inline bool sizeToPairCount(std::size_t value,
                            std::uint64_t& result) noexcept {
    if constexpr (sizeof(std::size_t) > sizeof(std::uint64_t)) {
        if (value > static_cast<std::size_t>(
                        std::numeric_limits<std::uint64_t>::max()))
            return false;
    }
    result = static_cast<std::uint64_t>(value);
    return true;
}

template <typename Key, typename Projection>
bool countCrossRoleMatches(const std::vector<HbtSite>& entry_sites,
                           const std::vector<HbtSite>& exit_sites,
                           Projection projection,
                           std::uint64_t& matches) {
    std::map<Key, std::uint64_t> entry_counts;
    std::map<Key, std::uint64_t> exit_counts;
    auto count = [](const std::vector<HbtSite>& sites,
                    Projection key,
                    std::map<Key, std::uint64_t>& counts) {
        for (const HbtSite& site : sites) {
            std::uint64_t& value = counts[key(site)];
            if (!checkedHbtPairCountIncrement(value)) return false;
        }
        return true;
    };
    if (!count(entry_sites, projection, entry_counts) ||
        !count(exit_sites, projection, exit_counts))
        return false;

    matches = 0;
    for (const auto& entry : entry_counts) {
        const auto exit = exit_counts.find(entry.first);
        if (exit == exit_counts.end()) continue;
        std::uint64_t product = 0;
        std::uint64_t next = 0;
        if (!checkedHbtPairCountMultiply(
                entry.second, exit->second, product) ||
            !checkedHbtPairCountAdd(matches, product, next))
            return false;
        matches = next;
    }
    return true;
}

inline bool countStructurallyLegalPairs(
    const std::vector<HbtSite>& entry_sites,
    const std::vector<HbtSite>& exit_sites,
    std::uint64_t& pair_count) {
    std::uint64_t entry_count = 0;
    std::uint64_t exit_count = 0;
    std::uint64_t cartesian_count = 0;
    if (!sizeToPairCount(entry_sites.size(), entry_count) ||
        !sizeToPairCount(exit_sites.size(), exit_count) ||
        !checkedHbtPairCountMultiply(
            entry_count, exit_count, cartesian_count))
        return false;

    std::uint64_t same_route_endpoint = 0;
    std::uint64_t same_borrowed_endpoint = 0;
    std::uint64_t same_stable_site = 0;
    if (!countCrossRoleMatches<PlacedGridPoint>(
            entry_sites, exit_sites,
            [](const HbtSite& site) { return site.route_endpoint; },
            same_route_endpoint) ||
        !countCrossRoleMatches<PlacedGridPoint>(
            entry_sites, exit_sites,
            [](const HbtSite& site) { return site.borrowed_endpoint; },
            same_borrowed_endpoint) ||
        !countCrossRoleMatches<StableHbtSiteId>(
            entry_sites, exit_sites,
            [](const HbtSite& site) { return site.stable_site_id; },
            same_stable_site))
        return false;

    // Stable-ID consistency and physical-key uniqueness are validated before
    // this function.  Therefore a pair sharing both endpoints is exactly a
    // same-stable-site pair.  Inclusion-exclusion counts every illegal pair
    // once without scanning the Cartesian product.
    std::uint64_t endpoint_matches = 0;
    if (!checkedHbtPairCountAdd(same_route_endpoint,
                                same_borrowed_endpoint,
                                endpoint_matches) ||
        endpoint_matches < same_stable_site)
        return false;
    const std::uint64_t illegal_count =
        endpoint_matches - same_stable_site;
    if (illegal_count > cartesian_count) return false;
    pair_count = cartesian_count - illegal_count;
    return true;
}

struct CompleteHbtPairDomain {
    DieId route_die = -1;
    DieId borrowed_die = -1;
    // These vectors are already ordered by the caller's deterministic static
    // ranking.  The cursor never truncates or re-sorts them.  Thus H3D score or
    // distance may affect service order, but never membership or identity.
    std::vector<HbtSite> entry_sites;
    std::vector<HbtSite> exit_sites;
    std::shared_ptr<const CompleteHbtSharedSiteAuthority> shared_authority;
    std::vector<std::size_t> entry_order;
    std::vector<std::size_t> exit_order;
    std::uint64_t pair_count = 0;
    std::size_t maximum_shell = 0;

    bool usesSharedAuthority() const noexcept {
        return shared_authority != nullptr;
    }
    std::size_t entrySize() const noexcept {
        return usesSharedAuthority() ? entry_order.size()
                                     : entry_sites.size();
    }
    std::size_t exitSize() const noexcept {
        return usesSharedAuthority() ? exit_order.size()
                                     : exit_sites.size();
    }
    const HbtSite& entrySite(std::size_t index) const {
        return usesSharedAuthority()
            ? shared_authority->sites[entry_order[index]]
            : entry_sites[index];
    }
    const HbtSite& exitSite(std::size_t index) const {
        return usesSharedAuthority()
            ? shared_authority->sites[exit_order[index]]
            : exit_sites[index];
    }
};

inline std::size_t shellEntryLowerBound(
    const CompleteHbtPairDomain& domain, std::size_t shell) {
    const std::size_t maximum_exit_index = domain.exitSize() - 1;
    return shell > maximum_exit_index ? shell - maximum_exit_index : 0;
}

inline std::size_t shellEntryUpperBound(
    const CompleteHbtPairDomain& domain, std::size_t shell) {
    return std::min(shell, domain.entrySize() - 1);
}

}  // namespace pair_cursor_detail

// Complete, deterministic, fair, and resumable cursor over a finite directed
// entry-site x exit-site domain.
//
// If entry rank is i and exit rank is j, the cursor visits anti-diagonal shells
// i + j = 0, 1, ... and increasing i inside a shell.  Every structurally legal
// directed pair therefore has one finite position.  In particular, (A, B) and
// (B, A) both survive when the role lists contain both sites.  There is no
// radius, top-K, max-sites, max-pairs, or score threshold.
//
// peek() leases but does not consume the current identity.  ack() is
// the only operation that advances.  A checkpoint taken before ack(),
// including one taken after peek(), resumes at the same identity and requires a
// fresh peek.  This prevents a deadline handoff from silently losing work.
class CompleteHbtPairCursor {
  public:
    class Checkpoint {
      public:
        bool valid() const noexcept {
            return valid_ && domain_ != nullptr;
        }
        std::uint64_t acknowledgedCount() const noexcept {
            return acknowledged_count_;
        }

      private:
        bool valid_ = false;
        std::shared_ptr<const pair_cursor_detail::CompleteHbtPairDomain>
            domain_;
        std::size_t shell_ = 0;
        std::size_t entry_index_ = 0;
        std::uint64_t acknowledged_count_ = 0;
        bool exhausted_ = false;

        friend class CompleteHbtPairCursor;
    };

    CompleteHbtPairCursor() = default;

    CompleteHbtPairCursor(DieId route_die,
                          DieId borrowed_die,
                          std::vector<HbtSite> ordered_entry_sites,
                          std::vector<HbtSite> ordered_exit_sites) {
        initialize(route_die, borrowed_die,
                   std::move(ordered_entry_sites),
                   std::move(ordered_exit_sites));
    }

    CompleteHbtPairCursor(
        std::shared_ptr<const CompleteHbtSharedSiteAuthority> authority,
        std::vector<std::size_t> ordered_entry_indices,
        std::vector<std::size_t> ordered_exit_indices) {
        initializeShared(std::move(authority),
                         std::move(ordered_entry_indices),
                         std::move(ordered_exit_indices));
    }

    CompleteHbtPairCursor(const CompleteHbtPairCursor&) = delete;
    CompleteHbtPairCursor& operator=(const CompleteHbtPairCursor&) = delete;
    CompleteHbtPairCursor(CompleteHbtPairCursor&&) noexcept = default;
    CompleteHbtPairCursor& operator=(CompleteHbtPairCursor&&) noexcept =
        default;

    bool valid() const noexcept {
        return error_ == CompleteHbtPairCursorError::None &&
               domain_ != nullptr;
    }
    CompleteHbtPairCursorError error() const noexcept { return error_; }
    bool exhausted() const noexcept { return valid() && exhausted_; }
    bool hasNext() const noexcept { return valid() && !exhausted_; }
    bool hasOutstandingPeek() const noexcept {
        return valid() && peeked_;
    }
    std::uint64_t acknowledgedCount() const noexcept {
        return acknowledged_count_;
    }
    std::uint64_t pairCount() const noexcept {
        return domain_ != nullptr ? domain_->pair_count : 0;
    }
    bool usesSharedSiteAuthority() const noexcept {
        return domain_ != nullptr && domain_->usesSharedAuthority();
    }
    const void* sharedSiteAuthorityIdentity() const noexcept {
        return usesSharedSiteAuthority()
            ? static_cast<const void*>(domain_->shared_authority.get())
            : nullptr;
    }
    std::size_t sharedSiteCount() const noexcept {
        return usesSharedSiteAuthority()
            ? domain_->shared_authority->sites.size() : 0;
    }
    std::size_t perCursorOrderEntryCount() const noexcept {
        return usesSharedSiteAuthority()
            ? domain_->entry_order.size() + domain_->exit_order.size() : 0;
    }
    std::size_t perCursorOwnedSiteIdentityCount() const noexcept {
        return domain_ != nullptr
            ? domain_->entry_sites.size() + domain_->exit_sites.size() : 0;
    }
    std::optional<std::size_t> currentShell() const noexcept {
        if (!hasNext()) return std::nullopt;
        return shell_;
    }

    std::optional<DirectedHbtPairIdentity> peek() {
        if (!hasNext()) return std::nullopt;
        if (!currentPositionValid(*domain_, shell_, entry_index_)) {
            fail(CompleteHbtPairCursorError::EnumerationInvariantViolation);
            return std::nullopt;
        }
        peeked_ = true;
        const std::size_t exit_index = shell_ - entry_index_;
        return DirectedHbtPairIdentity{
            domain_->entrySite(entry_index_),
            domain_->exitSite(exit_index)};
    }

    bool ack() {
        if (!valid()) return false;
        if (exhausted_ || !peeked_) {
            fail(CompleteHbtPairCursorError::AcknowledgeWithoutPeek);
            return false;
        }

        std::uint64_t next_count = acknowledged_count_;
        if (!checkedHbtPairCountIncrement(next_count) ||
            next_count > domain_->pair_count) {
            fail(CompleteHbtPairCursorError::PairCountExhausted);
            return false;
        }

        peeked_ = false;
        advanceRawPosition();
        seekStructurallyLegalPair();
        acknowledged_count_ = next_count;

        const bool count_says_complete =
            acknowledged_count_ == domain_->pair_count;
        if (count_says_complete != exhausted_) {
            fail(CompleteHbtPairCursorError::EnumerationInvariantViolation);
            return false;
        }
        return true;
    }

    Checkpoint checkpoint() const {
        Checkpoint state;
        if (!valid()) return state;
        state.valid_ = true;
        state.domain_ = domain_;
        state.shell_ = shell_;
        state.entry_index_ = entry_index_;
        state.acknowledged_count_ = acknowledged_count_;
        state.exhausted_ = exhausted_;
        return state;
    }

    bool restore(const Checkpoint& state) {
        if (!valid() || !state.valid() ||
            state.domain_.get() != domain_.get() ||
            !checkpointPositionValid(state))
            return false;
        shell_ = state.shell_;
        entry_index_ = state.entry_index_;
        acknowledged_count_ = state.acknowledged_count_;
        exhausted_ = state.exhausted_;
        // A lease is deliberately not transferable.  The candidate remains
        // current, so the resumed evaluator must peek and validate it again.
        peeked_ = false;
        return true;
    }

    static CompleteHbtPairCursor resume(const Checkpoint& state) {
        CompleteHbtPairCursor cursor;
        if (!state.valid() || !cursor.checkpointPositionValid(state)) {
            cursor.error_ = CompleteHbtPairCursorError::InvalidCheckpoint;
            return cursor;
        }
        cursor.domain_ = state.domain_;
        cursor.shell_ = state.shell_;
        cursor.entry_index_ = state.entry_index_;
        cursor.acknowledged_count_ = state.acknowledged_count_;
        cursor.exhausted_ = state.exhausted_;
        cursor.peeked_ = false;
        cursor.error_ = CompleteHbtPairCursorError::None;
        return cursor;
    }

  private:
    std::shared_ptr<const pair_cursor_detail::CompleteHbtPairDomain> domain_;
    CompleteHbtPairCursorError error_ =
        CompleteHbtPairCursorError::InvalidCheckpoint;
    std::size_t shell_ = 0;
    std::size_t entry_index_ = 0;
    std::uint64_t acknowledged_count_ = 0;
    bool exhausted_ = false;
    bool peeked_ = false;

    void initialize(DieId route_die,
                    DieId borrowed_die,
                    std::vector<HbtSite> ordered_entry_sites,
                    std::vector<HbtSite> ordered_exit_sites) {
        if (route_die < 0 || borrowed_die < 0 ||
            route_die == borrowed_die) {
            error_ = CompleteHbtPairCursorError::InvalidDieDomain;
            return;
        }

        auto candidate =
            std::make_shared<pair_cursor_detail::CompleteHbtPairDomain>();
        candidate->route_die = route_die;
        candidate->borrowed_die = borrowed_die;
        candidate->entry_sites = std::move(ordered_entry_sites);
        candidate->exit_sites = std::move(ordered_exit_sites);

        std::map<StableHbtSiteId, HbtSite> stable_id_authority;
        std::map<pair_cursor_detail::PhysicalHbtSiteKey, StableHbtSiteId>
            physical_authority;
        if (!validateRoleSites(candidate->entry_sites, true, *candidate,
                               stable_id_authority,
                               physical_authority) ||
            !validateRoleSites(candidate->exit_sites, false, *candidate,
                               stable_id_authority,
                               physical_authority))
            return;

        if (!candidate->entry_sites.empty() &&
            !candidate->exit_sites.empty()) {
            if (!checkedHbtPairShellAdd(
                    candidate->entry_sites.size() - 1,
                    candidate->exit_sites.size() - 1,
                    candidate->maximum_shell)) {
                error_ = CompleteHbtPairCursorError::ShellIndexExhausted;
                return;
            }
        }

        if (!pair_cursor_detail::countStructurallyLegalPairs(
                candidate->entry_sites, candidate->exit_sites,
                candidate->pair_count)) {
            error_ = CompleteHbtPairCursorError::PairCountExhausted;
            return;
        }

        domain_ = std::move(candidate);
        error_ = CompleteHbtPairCursorError::None;
        acknowledged_count_ = 0;
        peeked_ = false;
        if (domain_->pair_count == 0) {
            exhausted_ = true;
            return;
        }
        exhausted_ = false;
        shell_ = 0;
        entry_index_ = pair_cursor_detail::shellEntryLowerBound(
            *domain_, shell_);
        seekStructurallyLegalPair();
        if (exhausted_) {
            fail(CompleteHbtPairCursorError::EnumerationInvariantViolation);
        }
    }

    void initializeShared(
        std::shared_ptr<const CompleteHbtSharedSiteAuthority> authority,
        std::vector<std::size_t> ordered_entry_indices,
        std::vector<std::size_t> ordered_exit_indices) {
        if (authority == nullptr || authority->route_die < 0 ||
            authority->borrowed_die < 0 ||
            authority->route_die == authority->borrowed_die) {
            error_ =
                CompleteHbtPairCursorError::InvalidSharedSiteAuthority;
            return;
        }
        const std::size_t site_count = authority->sites.size();
        if (ordered_entry_indices.size() != site_count ||
            ordered_exit_indices.size() != site_count) {
            error_ = CompleteHbtPairCursorError::InvalidSharedSiteOrder;
            return;
        }
        auto is_permutation = [site_count] (
            const std::vector<std::size_t>& order) {
            std::vector<unsigned char> seen(site_count, 0);
            for (std::size_t index : order) {
                if (index >= site_count || seen[index] != 0) return false;
                seen[index] = 1;
            }
            return true;
        };
        if (!is_permutation(ordered_entry_indices) ||
            !is_permutation(ordered_exit_indices)) {
            error_ = CompleteHbtPairCursorError::InvalidSharedSiteOrder;
            return;
        }

        auto candidate =
            std::make_shared<pair_cursor_detail::CompleteHbtPairDomain>();
        candidate->route_die = authority->route_die;
        candidate->borrowed_die = authority->borrowed_die;

        if (authority->structural_domain_validated) {
            candidate->pair_count =
                authority->structurally_legal_pair_count;
            candidate->maximum_shell = authority->maximum_shell;
        } else {
            // Compatibility path for independently constructed authorities.
            // Production authorities carry the interface-wide proof above.
            std::vector<HbtSite> entry_sites;
            std::vector<HbtSite> exit_sites;
            entry_sites.reserve(site_count);
            exit_sites.reserve(site_count);
            for (std::size_t index : ordered_entry_indices)
                entry_sites.push_back(authority->sites[index]);
            for (std::size_t index : ordered_exit_indices)
                exit_sites.push_back(authority->sites[index]);

            std::map<StableHbtSiteId, HbtSite> stable_id_authority;
            std::map<pair_cursor_detail::PhysicalHbtSiteKey,
                     StableHbtSiteId> physical_authority;
            if (!validateRoleSites(entry_sites, true, *candidate,
                                   stable_id_authority,
                                   physical_authority) ||
                !validateRoleSites(exit_sites, false, *candidate,
                                   stable_id_authority,
                                   physical_authority))
                return;
            if (site_count != 0 &&
                !checkedHbtPairShellAdd(
                    site_count - 1, site_count - 1,
                    candidate->maximum_shell)) {
                error_ = CompleteHbtPairCursorError::ShellIndexExhausted;
                return;
            }
            if (!pair_cursor_detail::countStructurallyLegalPairs(
                    entry_sites, exit_sites, candidate->pair_count)) {
                error_ = CompleteHbtPairCursorError::PairCountExhausted;
                return;
            }
        }

        candidate->shared_authority = std::move(authority);
        candidate->entry_order = std::move(ordered_entry_indices);
        candidate->exit_order = std::move(ordered_exit_indices);

        domain_ = std::move(candidate);
        error_ = CompleteHbtPairCursorError::None;
        acknowledged_count_ = 0;
        peeked_ = false;
        if (domain_->pair_count == 0) {
            exhausted_ = true;
            return;
        }
        exhausted_ = false;
        shell_ = 0;
        entry_index_ = pair_cursor_detail::shellEntryLowerBound(
            *domain_, shell_);
        seekStructurallyLegalPair();
        if (exhausted_)
            fail(CompleteHbtPairCursorError::EnumerationInvariantViolation);
    }

    bool validateRoleSites(
        const std::vector<HbtSite>& sites,
        bool entry_role,
        const pair_cursor_detail::CompleteHbtPairDomain& candidate,
        std::map<StableHbtSiteId, HbtSite>& stable_id_authority,
        std::map<pair_cursor_detail::PhysicalHbtSiteKey,
                 StableHbtSiteId>& physical_authority) {
        std::set<StableHbtSiteId> role_ids;
        for (const HbtSite& site : sites) {
            if (!detail::validHbtSiteForBorrowedDie(
                    site, candidate.borrowed_die) ||
                site.route_endpoint.die != candidate.route_die) {
                error_ = CompleteHbtPairCursorError::InvalidHbtSite;
                return false;
            }
            if (!role_ids.insert(site.stable_site_id).second) {
                error_ = entry_role
                    ? CompleteHbtPairCursorError::DuplicateEntrySite
                    : CompleteHbtPairCursorError::DuplicateExitSite;
                return false;
            }

            const auto stable =
                stable_id_authority.emplace(site.stable_site_id, site);
            if (!stable.second && !(stable.first->second == site)) {
                error_ = CompleteHbtPairCursorError::
                    ConflictingStableSiteIdentity;
                return false;
            }
            const auto physical = physical_authority.emplace(
                pair_cursor_detail::physicalKey(site),
                site.stable_site_id);
            if (!physical.second &&
                physical.first->second != site.stable_site_id) {
                error_ =
                    CompleteHbtPairCursorError::DuplicatePhysicalHbtSite;
                return false;
            }
        }
        return true;
    }

    void fail(CompleteHbtPairCursorError error) noexcept {
        error_ = error;
        exhausted_ = false;
        peeked_ = false;
    }

    bool checkpointPositionValid(const Checkpoint& state) const {
        if (!state.valid() ||
            state.acknowledged_count_ > state.domain_->pair_count)
            return false;
        if (state.exhausted_)
            return state.acknowledged_count_ ==
                   state.domain_->pair_count;
        if (state.acknowledged_count_ >= state.domain_->pair_count)
            return false;
        return currentPositionValid(*state.domain_, state.shell_,
                                    state.entry_index_);
    }

    static bool currentPositionValid(
        const pair_cursor_detail::CompleteHbtPairDomain& domain,
        std::size_t shell,
        std::size_t entry_index) {
        if (domain.entrySize() == 0 || domain.exitSize() == 0 ||
            shell > domain.maximum_shell)
            return false;
        const std::size_t lower =
            pair_cursor_detail::shellEntryLowerBound(domain, shell);
        const std::size_t upper =
            pair_cursor_detail::shellEntryUpperBound(domain, shell);
        if (entry_index < lower || entry_index > upper) return false;
        const std::size_t exit_index = shell - entry_index;
        return exit_index < domain.exitSize() &&
               pair_cursor_detail::pairStructurallyLegal(
                   domain.entrySite(entry_index),
                   domain.exitSite(exit_index));
    }

    void advanceRawPosition() noexcept {
        if (exhausted_ || domain_ == nullptr) return;
        const std::size_t upper =
            pair_cursor_detail::shellEntryUpperBound(*domain_, shell_);
        if (entry_index_ < upper) {
            ++entry_index_;
            return;
        }
        if (shell_ == domain_->maximum_shell) {
            exhausted_ = true;
            return;
        }
        ++shell_;
        entry_index_ = pair_cursor_detail::shellEntryLowerBound(
            *domain_, shell_);
    }

    void seekStructurallyLegalPair() noexcept {
        while (!exhausted_) {
            const std::size_t exit_index = shell_ - entry_index_;
            if (pair_cursor_detail::pairStructurallyLegal(
                    domain_->entrySite(entry_index_),
                    domain_->exitSite(exit_index)))
                return;
            advanceRawPosition();
        }
    }
};

}  // namespace metal_sharing
}  // namespace f3dgr

// ---- HBT complete role-site domain and cursor adapters ----

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace f3dgr {
namespace metal_sharing {

enum class CompleteHbtRoleSiteDomainError : unsigned char {
    None = 0,
    InvalidRegion,
    InvalidDieDomain,
    InvalidDemandFactor,
    InvalidCapacityTolerance,
    DuplicateStableSiteId,
    DuplicatePhysicalSite,
    CounterExhausted,
};

struct CompleteHbtRoleSiteDomainPolicy {
    // This is a numerical feasibility tolerance, not a candidate budget.
    // There is deliberately no max-sites, max-pairs, radius, or score gate.
    double capacity_tolerance = 1.0e-9;
};

// One immutable HBT site in one attachment-region role.  Region distance and
// resource price are traversal-order metadata only.  They do not participate
// in the directed pair identity created by CompleteHbtPairCursor.
struct CompleteHbtRoleSite {
    std::size_t source_site_index = 0;
    int site_id = -1;
    int route_node = -1;
    int borrowed_node = -1;
    int route_die = -1;
    int borrowed_die = -1;
    PlanarPoint route_point;
    PlanarPoint borrowed_point;
    std::uint64_t region_distance = 0;
    double resource_price = 0.0;

    friend bool operator==(const CompleteHbtRoleSite& lhs,
                           const CompleteHbtRoleSite& rhs) {
        return std::tie(lhs.source_site_index, lhs.site_id,
                        lhs.route_node, lhs.borrowed_node,
                        lhs.route_die, lhs.borrowed_die,
                        lhs.route_point.x, lhs.route_point.y,
                        lhs.borrowed_point.x, lhs.borrowed_point.y,
                        lhs.region_distance, lhs.resource_price) ==
               std::tie(rhs.source_site_index, rhs.site_id,
                        rhs.route_node, rhs.borrowed_node,
                        rhs.route_die, rhs.borrowed_die,
                        rhs.route_point.x, rhs.route_point.y,
                        rhs.borrowed_point.x, rhs.borrowed_point.y,
                        rhs.region_distance, rhs.resource_price);
    }
};

struct CompleteHbtRoleSiteDomainStats {
    std::uint64_t input_sites = 0;
    std::uint64_t structurally_invalid_sites = 0;
    std::uint64_t wrong_borrowed_die_sites = 0;
    std::uint64_t zero_capacity_sites = 0;
    // The requested use itself does not fit in the immutable site capacity.
    // Current occupancy is deliberately not a membership gate.
    std::uint64_t capacity_infeasible_sites = 0;
    std::uint64_t member_sites = 0;
};

struct CompleteHbtRoleSiteDomain {
    CompleteHbtRoleSiteDomainError error =
        CompleteHbtRoleSiteDomainError::InvalidRegion;
    int route_die = -1;
    int borrowed_die = -1;
    std::vector<CompleteHbtRoleSite> entry_sites;
    std::vector<CompleteHbtRoleSite> exit_sites;
    CompleteHbtRoleSiteDomainStats stats;

    bool valid() const noexcept {
        return error == CompleteHbtRoleSiteDomainError::None;
    }
};

namespace complete_role_site_detail {

inline std::uint64_t axisDistanceToInterval(int coordinate,
                                            int low,
                                            int high) noexcept {
    if (coordinate < low) {
        return static_cast<std::uint64_t>(
            static_cast<std::int64_t>(low) -
            static_cast<std::int64_t>(coordinate));
    }
    if (coordinate > high) {
        return static_cast<std::uint64_t>(
            static_cast<std::int64_t>(coordinate) -
            static_cast<std::int64_t>(high));
    }
    return 0;
}

inline std::uint64_t safeManhattanDistanceToRegion(
    const PlanarPoint& point,
    const ManhattanOptimalRegion& region) noexcept {
    const std::uint64_t dx = axisDistanceToInterval(
        point.x, region.x_lo, region.x_hi);
    const std::uint64_t dy = axisDistanceToInterval(
        point.y, region.y_lo, region.y_hi);
    // Each axis difference is at most UINT32_MAX for int coordinates, so the
    // sum is representable in uint64_t.
    return dx + dy;
}

inline int resourcePriceClass(double price) noexcept {
    if (std::isnan(price)) return 3;
    if (price == -std::numeric_limits<double>::infinity()) return 0;
    if (std::isfinite(price)) return 1;
    return 2;  // positive infinity
}

inline bool roleSiteLess(const CompleteHbtRoleSite& lhs,
                         const CompleteHbtRoleSite& rhs) {
    if (lhs.region_distance != rhs.region_distance)
        return lhs.region_distance < rhs.region_distance;
    const int lhs_class = resourcePriceClass(lhs.resource_price);
    const int rhs_class = resourcePriceClass(rhs.resource_price);
    if (lhs_class != rhs_class) return lhs_class < rhs_class;
    if (lhs_class == 1 && lhs.resource_price != rhs.resource_price)
        return lhs.resource_price < rhs.resource_price;
    return std::tie(lhs.site_id, lhs.route_node, lhs.borrowed_node,
                    lhs.route_point.x, lhs.route_point.y,
                    lhs.borrowed_point.x, lhs.borrowed_point.y,
                    lhs.source_site_index) <
           std::tie(rhs.site_id, rhs.route_node, rhs.borrowed_node,
                    rhs.route_point.x, rhs.route_point.y,
                    rhs.borrowed_point.x, rhs.borrowed_point.y,
                    rhs.source_site_index);
}

struct StableSiteGeometry {
    int lower_node = -1;
    int upper_node = -1;
    int lower_die = -1;
    int upper_die = -1;
    PlanarPoint lower_point;
    PlanarPoint upper_point;

    friend bool operator==(const StableSiteGeometry& lhs,
                           const StableSiteGeometry& rhs) {
        return std::tie(lhs.lower_node, lhs.upper_node,
                        lhs.lower_die, lhs.upper_die,
                        lhs.lower_point.x, lhs.lower_point.y,
                        lhs.upper_point.x, lhs.upper_point.y) ==
               std::tie(rhs.lower_node, rhs.upper_node,
                        rhs.lower_die, rhs.upper_die,
                        rhs.lower_point.x, rhs.lower_point.y,
                        rhs.upper_point.x, rhs.upper_point.y);
    }

    friend bool operator<(const StableSiteGeometry& lhs,
                          const StableSiteGeometry& rhs) {
        return std::tie(lhs.lower_node, lhs.upper_node,
                        lhs.lower_die, lhs.upper_die,
                        lhs.lower_point.x, lhs.lower_point.y,
                        lhs.upper_point.x, lhs.upper_point.y) <
               std::tie(rhs.lower_node, rhs.upper_node,
                        rhs.lower_die, rhs.upper_die,
                        rhs.lower_point.x, rhs.lower_point.y,
                        rhs.upper_point.x, rhs.upper_point.y);
    }
};

struct StableSiteGeometryHash {
    std::size_t operator()(const StableSiteGeometry& geometry) const noexcept {
        std::size_t hash = 1469598103934665603ULL;
        auto append = [&](int value) {
            const std::uint32_t word = static_cast<std::uint32_t>(value);
            for (int byte = 0; byte < 4; ++byte) {
                hash ^= static_cast<std::size_t>(
                    (word >> (8 * byte)) & 0xffU);
                hash *= static_cast<std::size_t>(1099511628211ULL);
            }
        };
        append(geometry.lower_node);
        append(geometry.upper_node);
        append(geometry.lower_die);
        append(geometry.upper_die);
        append(geometry.lower_point.x);
        append(geometry.lower_point.y);
        append(geometry.upper_point.x);
        append(geometry.upper_point.y);
        return hash;
    }
};

inline StableSiteGeometry siteGeometry(const OptimalRegionHbtSite& site) {
    return {site.lower_node, site.upper_node,
            site.lower_die, site.upper_die,
            site.lower_point, site.upper_point};
}

inline bool checkedStatIncrement(std::uint64_t& value) noexcept {
    return checkedHbtPairCountIncrement(value);
}

}  // namespace complete_role_site_detail

enum class CompleteHbtCurrentCapacityError : unsigned char {
    None = 0,
    InvalidDemandFactor,
    InvalidCapacityTolerance,
    InvalidResourceSnapshot,
    ArithmeticOverflow,
};

struct CompleteHbtCurrentCapacityResult {
    CompleteHbtCurrentCapacityError error =
        CompleteHbtCurrentCapacityError::InvalidResourceSnapshot;
    bool feasible = false;
    double effective_demand = 0.0;
    double after_image_demand = 0.0;

    bool valid() const noexcept {
        return error == CompleteHbtCurrentCapacityError::None;
    }
};

// Dynamic occupancy is checked only after a persistent cursor leases a site.
// It must never decide whether that site belongs to the finite sweep: a site
// occupied in revision r can become usable in revision r+1.  The caller must
// ack a completely evaluated rejection and schedule a fresh complete sweep
// after exhaustion whenever the environment revision changed mid-sweep.
inline CompleteHbtCurrentCapacityResult
revalidateCompleteHbtSiteCurrentCapacity(
    const OptimalRegionHbtSite& site,
    double demand_factor,
    double capacity_tolerance = 1.0e-9) {
    CompleteHbtCurrentCapacityResult result;
    if (!std::isfinite(demand_factor) || demand_factor <= 0.0) {
        result.error =
            CompleteHbtCurrentCapacityError::InvalidDemandFactor;
        return result;
    }
    if (!std::isfinite(capacity_tolerance) || capacity_tolerance < 0.0) {
        result.error =
            CompleteHbtCurrentCapacityError::InvalidCapacityTolerance;
        return result;
    }
    if (!std::isfinite(site.capacity) ||
        !std::isfinite(site.demand) ||
        !std::isfinite(site.releasable_demand)) {
        result.error =
            CompleteHbtCurrentCapacityError::InvalidResourceSnapshot;
        return result;
    }

    result.effective_demand = std::max(
        0.0, site.demand - std::max(0.0, site.releasable_demand));
    result.after_image_demand =
        result.effective_demand + demand_factor;
    if (!std::isfinite(result.effective_demand) ||
        !std::isfinite(result.after_image_demand)) {
        result.error = CompleteHbtCurrentCapacityError::ArithmeticOverflow;
        return result;
    }
    result.feasible = site.capacity > capacity_tolerance &&
        demand_factor <= site.capacity + capacity_tolerance &&
        result.after_image_demand <=
            site.capacity + capacity_tolerance;
    result.error = CompleteHbtCurrentCapacityError::None;
    return result;
}

// Builds two complete role-specific orderings of the same structurally legal
// HBT site authority.  A site need not lie inside either optimal region: its
// distance only determines when it is visited.  Membership depends only on
// immutable structure, die interface, positive capacity, and whether one use
// can ever fit.  Current demand/release and resource price cannot remove a
// site; they are re-read after peek() or used only for traversal ordering.
inline CompleteHbtRoleSiteDomain buildCompleteHbtRoleSiteDomain(
    const ManhattanOptimalRegion& first_region,
    const ManhattanOptimalRegion& second_region,
    int route_die,
    int borrowed_die,
    const std::vector<OptimalRegionHbtSite>& sites,
    double demand_factor,
    const CompleteHbtRoleSiteDomainPolicy& policy = {}) {
    CompleteHbtRoleSiteDomain domain;
    domain.route_die = route_die;
    domain.borrowed_die = borrowed_die;
    if (!first_region.valid || !second_region.valid) {
        domain.error = CompleteHbtRoleSiteDomainError::InvalidRegion;
        return domain;
    }
    if (route_die < 0 || borrowed_die < 0 ||
        route_die == borrowed_die) {
        domain.error = CompleteHbtRoleSiteDomainError::InvalidDieDomain;
        return domain;
    }
    if (!std::isfinite(demand_factor) || demand_factor <= 0.0) {
        domain.error =
            CompleteHbtRoleSiteDomainError::InvalidDemandFactor;
        return domain;
    }
    if (!std::isfinite(policy.capacity_tolerance) ||
        policy.capacity_tolerance < 0.0) {
        domain.error =
            CompleteHbtRoleSiteDomainError::InvalidCapacityTolerance;
        return domain;
    }

    // These are membership/uniqueness checks, not ordered traversals.  Using
    // node-based ordered maps here rebuilt two 4k-entry trees for every net
    // scope before the real deterministic role sort.  Reserved hash tables
    // preserve the same fail-closed checks without changing candidate order.
    std::unordered_map<int,
                       complete_role_site_detail::StableSiteGeometry>
        stable_site_authority;
    std::unordered_map<
        complete_role_site_detail::StableSiteGeometry, int,
        complete_role_site_detail::StableSiteGeometryHash>
        physical_site_authority;
    stable_site_authority.reserve(sites.size() * 2 + 1);
    physical_site_authority.reserve(sites.size() * 2 + 1);
    for (const OptimalRegionHbtSite& site : sites) {
        if (site.site_id < 0) continue;
        const auto geometry =
            complete_role_site_detail::siteGeometry(site);
        const auto stable = stable_site_authority.emplace(
            site.site_id, geometry);
        if (!stable.second) {
            domain.error =
                CompleteHbtRoleSiteDomainError::DuplicateStableSiteId;
            return domain;
        }
        const auto physical = physical_site_authority.emplace(
            geometry, site.site_id);
        if (!physical.second) {
            domain.error =
                CompleteHbtRoleSiteDomainError::DuplicatePhysicalSite;
            return domain;
        }
    }

    domain.entry_sites.reserve(sites.size());
    domain.exit_sites.reserve(sites.size());
    auto record = [&](std::uint64_t& counter) {
        if (complete_role_site_detail::checkedStatIncrement(counter))
            return true;
        domain.error = CompleteHbtRoleSiteDomainError::CounterExhausted;
        return false;
    };
    for (std::size_t site_index = 0; site_index < sites.size();
         ++site_index) {
        if (!record(domain.stats.input_sites)) return domain;
        const OptimalRegionHbtSite& site = sites[site_index];
        int site_borrowed_die = -1;
        int route_node = -1;
        int borrowed_node = -1;
        PlanarPoint route_point;
        PlanarPoint borrowed_point;
        if (site.site_id < 0 || site.lower_node < 0 ||
            site.upper_node < 0 || site.lower_node == site.upper_node ||
            !siteConnectsRouteDie(
                site, route_die, site_borrowed_die,
                route_node, borrowed_node,
                route_point, borrowed_point) ||
            route_node < 0 || borrowed_node < 0 ||
            !std::isfinite(site.capacity)) {
            if (!record(domain.stats.structurally_invalid_sites))
                return domain;
            continue;
        }
        if (site_borrowed_die != borrowed_die) {
            if (!record(domain.stats.wrong_borrowed_die_sites))
                return domain;
            continue;
        }
        if (site.capacity <= policy.capacity_tolerance) {
            if (!record(domain.stats.zero_capacity_sites)) return domain;
            continue;
        }
        if (demand_factor >
            site.capacity + policy.capacity_tolerance) {
            if (!record(domain.stats.capacity_infeasible_sites))
                return domain;
            continue;
        }

        CompleteHbtRoleSite base;
        base.source_site_index = site_index;
        base.site_id = site.site_id;
        base.route_node = route_node;
        base.borrowed_node = borrowed_node;
        base.route_die = route_die;
        base.borrowed_die = borrowed_die;
        base.route_point = route_point;
        base.borrowed_point = borrowed_point;
        base.resource_price = site.resource_price;

        CompleteHbtRoleSite entry = base;
        entry.region_distance =
            complete_role_site_detail::safeManhattanDistanceToRegion(
                route_point, first_region);
        CompleteHbtRoleSite exit = base;
        exit.region_distance =
            complete_role_site_detail::safeManhattanDistanceToRegion(
                route_point, second_region);
        domain.entry_sites.push_back(std::move(entry));
        domain.exit_sites.push_back(std::move(exit));
        if (!record(domain.stats.member_sites)) return domain;
    }

    std::sort(domain.entry_sites.begin(), domain.entry_sites.end(),
              complete_role_site_detail::roleSiteLess);
    std::sort(domain.exit_sites.begin(), domain.exit_sites.end(),
              complete_role_site_detail::roleSiteLess);
    domain.error = CompleteHbtRoleSiteDomainError::None;
    return domain;
}

enum class CompleteHbtRoleSiteAdapterError : unsigned char {
    None = 0,
    InvalidRoleSiteDomain,
    NodeDecodeFailed,
    DecodedGeometryMismatch,
    SharedAuthorityMismatch,
    PairCursorRejectedDomain,
};

struct CompleteHbtRoleSiteCursorAdapterResult {
    CompleteHbtRoleSiteAdapterError error =
        CompleteHbtRoleSiteAdapterError::InvalidRoleSiteDomain;
    CompleteHbtPairCursor cursor;

    bool valid() const noexcept {
        return error == CompleteHbtRoleSiteAdapterError::None &&
               cursor.valid();
    }
};

// DecodeNode must return optional<PlacedGridPoint>.  The +1 stable-ID encoding
// keeps H3D site_id==0 valid while reserving HbtSite's zero sentinel.
template <typename DecodeNode>
CompleteHbtRoleSiteCursorAdapterResult
adaptCompleteHbtRoleSiteDomainToPairCursor(
    const CompleteHbtRoleSiteDomain& domain,
    DecodeNode decode_node) {
    CompleteHbtRoleSiteCursorAdapterResult result;
    if (!domain.valid()) return result;

    auto convert = [&](const std::vector<CompleteHbtRoleSite>& role_sites,
                       std::vector<HbtSite>& converted) {
        converted.clear();
        converted.reserve(role_sites.size());
        for (const CompleteHbtRoleSite& role_site : role_sites) {
            const std::optional<PlacedGridPoint> route =
                decode_node(role_site.route_node);
            const std::optional<PlacedGridPoint> borrowed =
                decode_node(role_site.borrowed_node);
            if (!route.has_value() || !borrowed.has_value()) {
                result.error =
                    CompleteHbtRoleSiteAdapterError::NodeDecodeFailed;
                return false;
            }
            if (route->die != domain.route_die ||
                borrowed->die != domain.borrowed_die ||
                route->x != role_site.route_point.x ||
                route->y != role_site.route_point.y ||
                borrowed->x != role_site.borrowed_point.x ||
                borrowed->y != role_site.borrowed_point.y) {
                result.error = CompleteHbtRoleSiteAdapterError::
                    DecodedGeometryMismatch;
                return false;
            }
            converted.push_back(
                {static_cast<StableHbtSiteId>(role_site.site_id) +
                     UINT64_C(1),
                 *route, *borrowed, true});
        }
        return true;
    };

    std::vector<HbtSite> entry_sites;
    std::vector<HbtSite> exit_sites;
    if (!convert(domain.entry_sites, entry_sites) ||
        !convert(domain.exit_sites, exit_sites))
        return result;

    result.cursor = CompleteHbtPairCursor(
        domain.route_die, domain.borrowed_die,
        std::move(entry_sites), std::move(exit_sites));
    if (!result.cursor.valid()) {
        result.error =
            CompleteHbtRoleSiteAdapterError::PairCursorRejectedDomain;
        return result;
    }
    result.error = CompleteHbtRoleSiteAdapterError::None;
    return result;
}

enum class CompleteHbtSharedSiteAuthorityBuildError : unsigned char {
    None = 0,
    InvalidRoleSiteDomain,
    NodeDecodeFailed,
    DecodedGeometryMismatch,
    PairDomainInvalid,
};

struct CompleteHbtSharedSiteAuthorityBuildResult {
    CompleteHbtSharedSiteAuthorityBuildError error =
        CompleteHbtSharedSiteAuthorityBuildError::InvalidRoleSiteDomain;
    std::shared_ptr<const CompleteHbtSharedSiteAuthority> authority;

    bool valid() const noexcept {
        return error == CompleteHbtSharedSiteAuthorityBuildError::None &&
               authority != nullptr;
    }
};

// Build one immutable identity table for a directed die interface.  Production
// caches this object and every per-net cursor shares it; region distance,
// resource price, current demand, and release are deliberately absent.
template <typename DecodeNode>
CompleteHbtSharedSiteAuthorityBuildResult
buildCompleteHbtSharedSiteAuthority(
    const CompleteHbtRoleSiteDomain& domain,
    DecodeNode decode_node) {
    CompleteHbtSharedSiteAuthorityBuildResult result;
    if (!domain.valid()) return result;

    auto authority = std::make_shared<CompleteHbtSharedSiteAuthority>();
    authority->route_die = domain.route_die;
    authority->borrowed_die = domain.borrowed_die;
    authority->sites.reserve(domain.entry_sites.size());
    for (const CompleteHbtRoleSite& role_site : domain.entry_sites) {
        const std::optional<PlacedGridPoint> route =
            decode_node(role_site.route_node);
        const std::optional<PlacedGridPoint> borrowed =
            decode_node(role_site.borrowed_node);
        if (!route.has_value() || !borrowed.has_value()) {
            result.error =
                CompleteHbtSharedSiteAuthorityBuildError::NodeDecodeFailed;
            return result;
        }
        if (route->die != domain.route_die ||
            borrowed->die != domain.borrowed_die ||
            route->x != role_site.route_point.x ||
            route->y != role_site.route_point.y ||
            borrowed->x != role_site.borrowed_point.x ||
            borrowed->y != role_site.borrowed_point.y) {
            result.error = CompleteHbtSharedSiteAuthorityBuildError::
                DecodedGeometryMismatch;
            return result;
        }
        authority->sites.push_back(
            {static_cast<StableHbtSiteId>(role_site.site_id) + UINT64_C(1),
             *route, *borrowed, true});
    }
    std::sort(authority->sites.begin(), authority->sites.end(),
              [](const HbtSite& lhs, const HbtSite& rhs) {
                  return lhs.stable_site_id < rhs.stable_site_id;
              });
    authority->index_by_stable_site_id.reserve(
        authority->sites.size() * 2 + 1);
    for (std::size_t index = 0; index < authority->sites.size(); ++index) {
        if (!authority->index_by_stable_site_id.emplace(
                authority->sites[index].stable_site_id, index).second) {
            result.error = CompleteHbtSharedSiteAuthorityBuildError::
                DecodedGeometryMismatch;
            return result;
        }
    }
    if (!authority->sites.empty() &&
        !checkedHbtPairShellAdd(
            authority->sites.size() - 1,
            authority->sites.size() - 1,
            authority->maximum_shell)) {
        result.error = CompleteHbtSharedSiteAuthorityBuildError::
            PairDomainInvalid;
        return result;
    }
    if (!pair_cursor_detail::countStructurallyLegalPairs(
            authority->sites, authority->sites,
            authority->structurally_legal_pair_count)) {
        result.error = CompleteHbtSharedSiteAuthorityBuildError::
            PairDomainInvalid;
        return result;
    }
    authority->structural_domain_validated = true;
    result.authority = std::move(authority);
    result.error = CompleteHbtSharedSiteAuthorityBuildError::None;
    return result;
}

// Shared-authority adapter.  It verifies every per-net ordered identity
// against the immutable table and stores only two index permutations in the
// resulting cursor.
template <typename DecodeNode>
CompleteHbtRoleSiteCursorAdapterResult
adaptCompleteHbtRoleSiteDomainToSharedPairCursor(
    const CompleteHbtRoleSiteDomain& domain,
    DecodeNode decode_node,
    std::shared_ptr<const CompleteHbtSharedSiteAuthority> authority) {
    CompleteHbtRoleSiteCursorAdapterResult result;
    if (!domain.valid()) return result;
    if (authority == nullptr ||
        authority->route_die != domain.route_die ||
        authority->borrowed_die != domain.borrowed_die ||
        authority->sites.size() != domain.entry_sites.size() ||
        authority->sites.size() != domain.exit_sites.size()) {
        result.error =
            CompleteHbtRoleSiteAdapterError::SharedAuthorityMismatch;
        return result;
    }

    if (authority->index_by_stable_site_id.size() !=
        authority->sites.size()) {
        result.error =
            CompleteHbtRoleSiteAdapterError::SharedAuthorityMismatch;
        return result;
    }
    auto convert_order = [&] (
        const std::vector<CompleteHbtRoleSite>& role_sites,
        std::vector<std::size_t>& order) {
        order.clear();
        order.reserve(role_sites.size());
        for (const CompleteHbtRoleSite& role_site : role_sites) {
            const std::optional<PlacedGridPoint> route =
                decode_node(role_site.route_node);
            const std::optional<PlacedGridPoint> borrowed =
                decode_node(role_site.borrowed_node);
            if (!route.has_value() || !borrowed.has_value()) {
                result.error =
                    CompleteHbtRoleSiteAdapterError::NodeDecodeFailed;
                return false;
            }
            const HbtSite expected{
                static_cast<StableHbtSiteId>(role_site.site_id) +
                    UINT64_C(1),
                *route, *borrowed, true};
            const auto found = authority->index_by_stable_site_id.find(
                expected.stable_site_id);
            if (found == authority->index_by_stable_site_id.end() ||
                !(authority->sites[found->second] == expected) ||
                route->die != domain.route_die ||
                borrowed->die != domain.borrowed_die ||
                route->x != role_site.route_point.x ||
                route->y != role_site.route_point.y ||
                borrowed->x != role_site.borrowed_point.x ||
                borrowed->y != role_site.borrowed_point.y) {
                result.error = CompleteHbtRoleSiteAdapterError::
                    SharedAuthorityMismatch;
                return false;
            }
            order.push_back(found->second);
        }
        return true;
    };

    std::vector<std::size_t> entry_order;
    std::vector<std::size_t> exit_order;
    if (!convert_order(domain.entry_sites, entry_order) ||
        !convert_order(domain.exit_sites, exit_order))
        return result;
    result.cursor = CompleteHbtPairCursor(
        std::move(authority), std::move(entry_order),
        std::move(exit_order));
    if (!result.cursor.valid()) {
        result.error =
            CompleteHbtRoleSiteAdapterError::PairCursorRejectedDomain;
        return result;
    }
    result.error = CompleteHbtRoleSiteAdapterError::None;
    return result;
}

}  // namespace metal_sharing
}  // namespace f3dgr

#endif  // F3DGR_HBT_CURSORS_EMITTED
#endif  // F3DGR_HBT_CURSORS_PART

// Hotspot trunk extraction is expanded at its original late aggregate
// boundary. It analyzes a supplied edge snapshot without committing routes.
#if defined(F3DGR_HBT_HOTSPOT_TRUNK_PART)
#ifndef F3DGR_HBT_HOTSPOT_TRUNK_EMITTED
#define F3DGR_HBT_HOTSPOT_TRUNK_EMITTED
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace f3dgr {

enum class HotspotTrunkEdgeKind : unsigned char {
    Wire = 0,
    Via = 1,
    Hbt = 2,
    PinAccessStub = 3,
};

struct HotspotTrunkEdge {
    int edge_id = -1;
    int slot = -1;
    int net_id = -1;
    int die = -1;
    int p0 = -1;
    int p1 = -1;
    int x0 = 0;
    int y0 = 0;
    int x1 = 0;
    int y1 = 0;
    unsigned char demand_factor = 0;
    HotspotTrunkEdgeKind kind = HotspotTrunkEdgeKind::Wire;
    bool active = false;
    bool demand_bearing = false;
    bool reroutable = false;
    // Ordered physical grid nodes covered by this canonical route slot.  Long
    // wires and multi-layer vias must include their interior nodes so branch,
    // AP, and overlapping-slot boundaries cannot hide inside a compressed edge.
    std::vector<int> unit_nodes;
};

struct HotspotTrunkRequest {
    int seed_edge_id = -1;
    int net_id = -1;
    int die = -1;
    unsigned char demand_factor = 0;
    int max_x_span = 0;
    int max_y_span = 0;
    int max_edges = 0;
    std::vector<int> protected_nodes;
};

enum class HotspotTrunkStopReason : unsigned char {
    End = 0,
    ProtectedNode = 1,
    Branch = 2,
    ResourceBoundary = 3,
    SpanLimit = 4,
};

enum class HotspotTrunkRejectReason : unsigned char {
    None = 0,
    SeedMissing = 1,
    DuplicateEdgeId = 2,
    SeedIneligible = 3,
    InvalidTopology = 4,
    Cycle = 5,
    DuplicateRouteSlot = 6,
    InvalidFrontier = 7,
    SeedHasInternalBoundary = 8,
};

struct HotspotTrunkResult {
    bool valid = false;
    HotspotTrunkRejectReason reject = HotspotTrunkRejectReason::None;
    HotspotTrunkStopReason first_stop = HotspotTrunkStopReason::End;
    HotspotTrunkStopReason second_stop = HotspotTrunkStopReason::End;
    int first_frontier = -1;
    int second_frontier = -1;
    std::vector<int> ordered_edge_ids;
    std::vector<int> edge_ids;
    std::vector<int> route_slots;
    // Every retained route component that touches the removed scope has one or
    // more boundary nodes here.  A linear trunk has two; a bounded branching
    // subtree may have up to request.max_edges + 1.
    std::vector<int> boundary_nodes;
    int branch_node_count = 0;
};

// Immutable preprocessing for repeated seeds in the same physical graph and
// protected-node domain. Edge indices refer to the accompanying input vector;
// request-specific seed, compatibility, limits and traversal stay in the query.
struct HotspotTrunkPreparedGeometry {
    HotspotTrunkRejectReason reject = HotspotTrunkRejectReason::None;
    std::unordered_map<int, std::size_t> edge_by_id;
    std::unordered_map<int, std::vector<int>> edge_nodes;
    std::unordered_map<int, std::vector<int>> physical_neighbors;
    std::unordered_map<std::uint64_t, std::vector<int>> step_owners;
    std::unordered_set<int> protected_nodes;
};

inline HotspotTrunkPreparedGeometry prepareHotspotTrunkGeometry(
    const std::vector<HotspotTrunkEdge>& input_edges,
    const std::vector<int>& protected_nodes) {
    HotspotTrunkPreparedGeometry prepared;
    auto step_key = [](int a, int b) {
        const std::uint32_t lo = static_cast<std::uint32_t>(std::min(a, b));
        const std::uint32_t hi = static_cast<std::uint32_t>(std::max(a, b));
        return (static_cast<std::uint64_t>(lo) << 32) |
               static_cast<std::uint64_t>(hi);
    };
    auto& edge_by_id = prepared.edge_by_id;
    edge_by_id.reserve(input_edges.size() * 2 + 1);
    auto& edge_nodes = prepared.edge_nodes;
    edge_nodes.reserve(input_edges.size() * 2 + 1);
    auto& physical_neighbors = prepared.physical_neighbors;
    physical_neighbors.reserve(input_edges.size() * 4 + 1);
    auto& step_owners = prepared.step_owners;
    step_owners.reserve(input_edges.size() * 4 + 1);
    for (std::size_t edge_index = 0; edge_index < input_edges.size(); ++edge_index) {
        const auto& edge = input_edges[edge_index];
        if (!edge_by_id.emplace(edge.edge_id, edge_index).second) {
            prepared.reject = HotspotTrunkRejectReason::DuplicateEdgeId;
            return prepared;
        }
        if (!edge.active) continue;
        if (edge.p0 < 0 || edge.p1 < 0 || edge.p0 == edge.p1) {
            prepared.reject = HotspotTrunkRejectReason::InvalidTopology;
            return prepared;
        }
        std::vector<int> nodes = edge.unit_nodes;
        if (nodes.empty()) nodes = {edge.p0, edge.p1};
        if (nodes.size() < 2) {
            prepared.reject = HotspotTrunkRejectReason::InvalidTopology;
            return prepared;
        }
        if (nodes.front() == edge.p1 && nodes.back() == edge.p0)
            std::reverse(nodes.begin(), nodes.end());
        if (nodes.front() != edge.p0 || nodes.back() != edge.p1) {
            prepared.reject = HotspotTrunkRejectReason::InvalidTopology;
            return prepared;
        }
        for (std::size_t index = 0; index + 1 < nodes.size(); ++index) {
            const int a = nodes[index];
            const int b = nodes[index + 1];
            if (a < 0 || b < 0 || a == b) {
                prepared.reject = HotspotTrunkRejectReason::InvalidTopology;
                return prepared;
            }
            physical_neighbors[a].push_back(b);
            physical_neighbors[b].push_back(a);
            step_owners[step_key(a, b)].push_back(edge.edge_id);
        }
        edge_nodes.emplace(edge.edge_id, std::move(nodes));
    }
    for (auto& entry : physical_neighbors) {
        auto& nodes = entry.second;
        std::sort(nodes.begin(), nodes.end());
        nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
    }
    for (auto& entry : step_owners) {
        auto& owners = entry.second;
        std::sort(owners.begin(), owners.end());
        owners.erase(std::unique(owners.begin(), owners.end()), owners.end());
    }

    prepared.protected_nodes.insert(protected_nodes.begin(), protected_nodes.end());
    return prepared;
}

inline HotspotTrunkResult extractDegreeTwoHotspotTrunk(
    const std::vector<HotspotTrunkEdge>& input_edges,
    const HotspotTrunkRequest& request,
    const HotspotTrunkPreparedGeometry* prepared_geometry = nullptr) {
    HotspotTrunkResult result;
    if (request.seed_edge_id < 0 || request.net_id < 0 ||
        request.die < 0 || request.demand_factor == 0) {
        result.reject = HotspotTrunkRejectReason::SeedIneligible;
        return result;
    }

    HotspotTrunkPreparedGeometry local_geometry;
    if (prepared_geometry == nullptr) {
        local_geometry = prepareHotspotTrunkGeometry(input_edges, request.protected_nodes);
        prepared_geometry = &local_geometry;
    }
    if (prepared_geometry->reject != HotspotTrunkRejectReason::None) {
        result.reject = prepared_geometry->reject;
        return result;
    }
    auto step_key = [](int a, int b) {
        const std::uint32_t lo = static_cast<std::uint32_t>(std::min(a, b));
        const std::uint32_t hi = static_cast<std::uint32_t>(std::max(a, b));
        return (static_cast<std::uint64_t>(lo) << 32) |
               static_cast<std::uint64_t>(hi);
    };
    const auto& edge_by_id = prepared_geometry->edge_by_id;
    const auto& edge_nodes = prepared_geometry->edge_nodes;
    const auto& physical_neighbors = prepared_geometry->physical_neighbors;
    const auto& step_owners = prepared_geometry->step_owners;
    const auto seed_it = edge_by_id.find(request.seed_edge_id);
    if (seed_it == edge_by_id.end()) {
        result.reject = HotspotTrunkRejectReason::SeedMissing;
        return result;
    }
    const HotspotTrunkEdge& seed = input_edges[seed_it->second];
    auto compatible = [&](const HotspotTrunkEdge& edge) {
        return edge.active && edge.demand_bearing && edge.reroutable &&
               edge.slot >= 1 && edge.net_id == request.net_id &&
               edge.die == request.die &&
               edge.demand_factor == request.demand_factor &&
               (edge.kind == HotspotTrunkEdgeKind::Wire ||
                edge.kind == HotspotTrunkEdgeKind::Via);
    };
    if (!compatible(seed) || seed.p0 < 0 || seed.p1 < 0 ||
        seed.p0 == seed.p1 || seed.kind != HotspotTrunkEdgeKind::Wire) {
        result.reject = HotspotTrunkRejectReason::SeedIneligible;
        return result;
    }

    const auto& protected_nodes = prepared_geometry->protected_nodes;
    auto edge_has_safe_interior = [&](const HotspotTrunkEdge& edge) {
        const auto nodes_it = edge_nodes.find(edge.edge_id);
        if (nodes_it == edge_nodes.end() || nodes_it->second.size() < 2)
            return false;
        const auto& nodes = nodes_it->second;
        for (std::size_t index = 1; index + 1 < nodes.size(); ++index) {
            const int node = nodes[index];
            if (protected_nodes.find(node) != protected_nodes.end())
                return false;
            const auto neighbor_it = physical_neighbors.find(node);
            if (neighbor_it == physical_neighbors.end() ||
                neighbor_it->second.size() != 2)
                return false;
            const auto before_it =
                step_owners.find(step_key(nodes[index - 1], node));
            const auto after_it =
                step_owners.find(step_key(node, nodes[index + 1]));
            if (before_it == step_owners.end() ||
                after_it == step_owners.end() ||
                before_it->second.size() != 1 ||
                after_it->second.size() != 1 ||
                before_it->second.front() != edge.edge_id ||
                after_it->second.front() != edge.edge_id)
                return false;
        }
        return true;
    };
    if (!edge_has_safe_interior(seed)) {
        result.reject = HotspotTrunkRejectReason::SeedHasInternalBoundary;
        return result;
    }
    std::unordered_set<int> visited;
    visited.reserve(input_edges.size() * 2 + 1);
    visited.insert(seed.edge_id);
    int trunk_xmin = std::min(seed.x0, seed.x1);
    int trunk_xmax = std::max(seed.x0, seed.x1);
    int trunk_ymin = std::min(seed.y0, seed.y1);
    int trunk_ymax = std::max(seed.y0, seed.y1);
    auto within_span_limit = [&](const HotspotTrunkEdge& edge) {
        if (request.max_edges > 0 &&
            static_cast<int>(visited.size()) + 1 > request.max_edges)
            return false;
        const int xmin = std::min(trunk_xmin, std::min(edge.x0, edge.x1));
        const int xmax = std::max(trunk_xmax, std::max(edge.x0, edge.x1));
        const int ymin = std::min(trunk_ymin, std::min(edge.y0, edge.y1));
        const int ymax = std::max(trunk_ymax, std::max(edge.y0, edge.y1));
        if (request.max_x_span > 0 && xmax - xmin > request.max_x_span)
            return false;
        if (request.max_y_span > 0 && ymax - ymin > request.max_y_span)
            return false;
        return true;
    };
    auto include_in_span = [&](const HotspotTrunkEdge& edge) {
        trunk_xmin = std::min(trunk_xmin, std::min(edge.x0, edge.x1));
        trunk_xmax = std::max(trunk_xmax, std::max(edge.x0, edge.x1));
        trunk_ymin = std::min(trunk_ymin, std::min(edge.y0, edge.y1));
        trunk_ymax = std::max(trunk_ymax, std::max(edge.y0, edge.y1));
    };

    struct DirectionResult {
        bool valid = true;
        int frontier = -1;
        HotspotTrunkStopReason stop = HotspotTrunkStopReason::End;
        std::vector<int> edge_ids;
    };
    auto expand = [&](int start_node, int incoming_edge_id) {
        DirectionResult direction;
        int node = start_node;
        int incoming = incoming_edge_id;
        while (true) {
            direction.frontier = node;
            if (protected_nodes.find(node) != protected_nodes.end()) {
                direction.stop = HotspotTrunkStopReason::ProtectedNode;
                return direction;
            }
            const auto neighbor_it = physical_neighbors.find(node);
            if (neighbor_it == physical_neighbors.end() ||
                neighbor_it->second.size() <= 1) {
                direction.stop = HotspotTrunkStopReason::End;
                return direction;
            }
            if (neighbor_it->second.size() != 2) {
                direction.stop = HotspotTrunkStopReason::Branch;
                return direction;
            }
            const auto incoming_nodes_it = edge_nodes.find(incoming);
            if (incoming_nodes_it == edge_nodes.end()) {
                direction.valid = false;
                return direction;
            }
            const auto& incoming_nodes = incoming_nodes_it->second;
            int incoming_neighbor = -1;
            if (incoming_nodes.front() == node)
                incoming_neighbor = incoming_nodes[1];
            else if (incoming_nodes.back() == node)
                incoming_neighbor = incoming_nodes[incoming_nodes.size() - 2];
            else {
                direction.valid = false;
                return direction;
            }
            const auto& neighbors = neighbor_it->second;
            int next_neighbor = -1;
            if (neighbors[0] == incoming_neighbor)
                next_neighbor = neighbors[1];
            else if (neighbors[1] == incoming_neighbor)
                next_neighbor = neighbors[0];
            else {
                direction.valid = false;
                return direction;
            }
            const auto owners_it = step_owners.find(step_key(node, next_neighbor));
            if (owners_it == step_owners.end() ||
                owners_it->second.size() != 1) {
                direction.stop = HotspotTrunkStopReason::Branch;
                return direction;
            }
            const int next_edge_id = owners_it->second.front();
            if (visited.find(next_edge_id) != visited.end()) {
                result.reject = HotspotTrunkRejectReason::Cycle;
                direction.valid = false;
                return direction;
            }
            const auto next_it = edge_by_id.find(next_edge_id);
            if (next_it == edge_by_id.end()) {
                direction.valid = false;
                return direction;
            }
            const HotspotTrunkEdge& next = input_edges[next_it->second];
            if (!compatible(next)) {
                direction.stop = HotspotTrunkStopReason::ResourceBoundary;
                return direction;
            }
            if (!edge_has_safe_interior(next)) {
                direction.stop = HotspotTrunkStopReason::Branch;
                return direction;
            }
            if (!within_span_limit(next)) {
                direction.stop = HotspotTrunkStopReason::SpanLimit;
                return direction;
            }
            int next_node = -1;
            if (next.p0 == node) next_node = next.p1;
            else if (next.p1 == node) next_node = next.p0;
            else {
                direction.stop = HotspotTrunkStopReason::Branch;
                return direction;
            }
            visited.insert(next_edge_id);
            include_in_span(next);
            direction.edge_ids.push_back(next_edge_id);
            incoming = next_edge_id;
            node = next_node;
        }
    };

    // Normalize the seed orientation so reversing an edge or permuting the
    // input edge list cannot change the chosen frontier pair.
    const int first_seed_node = std::min(seed.p0, seed.p1);
    const int second_seed_node = std::max(seed.p0, seed.p1);
    DirectionResult first = expand(first_seed_node, seed.edge_id);
    if (!first.valid) {
        if (result.reject == HotspotTrunkRejectReason::None)
            result.reject = HotspotTrunkRejectReason::InvalidTopology;
        return result;
    }
    DirectionResult second = expand(second_seed_node, seed.edge_id);
    if (!second.valid) {
        if (result.reject == HotspotTrunkRejectReason::None)
            result.reject = HotspotTrunkRejectReason::InvalidTopology;
        return result;
    }
    if (first.frontier < 0 || second.frontier < 0 ||
        first.frontier == second.frontier ||
        first.stop == HotspotTrunkStopReason::End ||
        second.stop == HotspotTrunkStopReason::End) {
        result.reject = HotspotTrunkRejectReason::InvalidFrontier;
        return result;
    }

    result.first_frontier = first.frontier;
    result.second_frontier = second.frontier;
    result.first_stop = first.stop;
    result.second_stop = second.stop;
    result.ordered_edge_ids.reserve(first.edge_ids.size() + 1 +
                                    second.edge_ids.size());
    for (auto it = first.edge_ids.rbegin(); it != first.edge_ids.rend(); ++it)
        result.ordered_edge_ids.push_back(*it);
    result.ordered_edge_ids.push_back(seed.edge_id);
    result.ordered_edge_ids.insert(result.ordered_edge_ids.end(),
                                   second.edge_ids.begin(),
                                   second.edge_ids.end());
    result.edge_ids = result.ordered_edge_ids;
    std::sort(result.edge_ids.begin(), result.edge_ids.end());
    result.edge_ids.erase(std::unique(result.edge_ids.begin(),
                                      result.edge_ids.end()),
                          result.edge_ids.end());
    result.route_slots.reserve(result.edge_ids.size());
    for (int edge_id : result.edge_ids) {
        const auto edge_it = edge_by_id.find(edge_id);
        if (edge_it == edge_by_id.end() || input_edges[edge_it->second].slot < 1) {
            result.reject = HotspotTrunkRejectReason::InvalidTopology;
            return result;
        }
        result.route_slots.push_back(input_edges[edge_it->second].slot);
    }
    std::sort(result.route_slots.begin(), result.route_slots.end());
    const auto unique_end = std::unique(result.route_slots.begin(),
                                        result.route_slots.end());
    if (unique_end != result.route_slots.end()) {
        result.reject = HotspotTrunkRejectReason::DuplicateRouteSlot;
        return result;
    }
    result.boundary_nodes = {result.first_frontier,
                             result.second_frontier};
    std::sort(result.boundary_nodes.begin(), result.boundary_nodes.end());
    result.boundary_nodes.erase(
        std::unique(result.boundary_nodes.begin(),
                    result.boundary_nodes.end()),
        result.boundary_nodes.end());
    result.valid = true;
    result.reject = HotspotTrunkRejectReason::None;
    return result;
}

// Grow a deterministic, connected, slot-atomic subtree around a hot seed.
// Unlike extractDegreeTwoHotspotTrunk, expansion may pass through a branch and
// retain every cut-side boundary.  It is deliberately small: callers use a
// max_edges limit of at most ten so the later paired-HBT reconnect remains a
// bounded exact candidate rather than a whole-net reroute.
inline HotspotTrunkResult extractBoundedHotspotSubtree(
    const std::vector<HotspotTrunkEdge>& input_edges,
    const HotspotTrunkRequest& request) {
    HotspotTrunkResult result;
    if (request.seed_edge_id < 0 || request.net_id < 0 ||
        request.die < 0 || request.demand_factor == 0 ||
        request.max_edges <= 0) {
        result.reject = HotspotTrunkRejectReason::SeedIneligible;
        return result;
    }

    std::unordered_map<int, const HotspotTrunkEdge*> edge_by_id;
    std::unordered_map<int, std::vector<int>> edge_nodes;
    std::unordered_map<int, std::vector<int>> incident_edges;
    std::unordered_map<int, std::vector<int>> physical_neighbors;
    edge_by_id.reserve(input_edges.size() * 2 + 1);
    edge_nodes.reserve(input_edges.size() * 2 + 1);
    incident_edges.reserve(input_edges.size() * 2 + 1);
    physical_neighbors.reserve(input_edges.size() * 4 + 1);
    for (const auto& edge : input_edges) {
        if (!edge_by_id.emplace(edge.edge_id, &edge).second) {
            result.reject = HotspotTrunkRejectReason::DuplicateEdgeId;
            return result;
        }
        if (!edge.active) continue;
        if (edge.p0 < 0 || edge.p1 < 0 || edge.p0 == edge.p1) {
            result.reject = HotspotTrunkRejectReason::InvalidTopology;
            return result;
        }
        std::vector<int> nodes = edge.unit_nodes;
        if (nodes.empty()) nodes = {edge.p0, edge.p1};
        if (nodes.size() < 2) {
            result.reject = HotspotTrunkRejectReason::InvalidTopology;
            return result;
        }
        if (nodes.front() == edge.p1 && nodes.back() == edge.p0)
            std::reverse(nodes.begin(), nodes.end());
        if (nodes.front() != edge.p0 || nodes.back() != edge.p1) {
            result.reject = HotspotTrunkRejectReason::InvalidTopology;
            return result;
        }
        for (std::size_t index = 0; index + 1 < nodes.size(); ++index) {
            const int a = nodes[index];
            const int b = nodes[index + 1];
            if (a < 0 || b < 0 || a == b) {
                result.reject = HotspotTrunkRejectReason::InvalidTopology;
                return result;
            }
            physical_neighbors[a].push_back(b);
            physical_neighbors[b].push_back(a);
        }
        incident_edges[edge.p0].push_back(edge.edge_id);
        incident_edges[edge.p1].push_back(edge.edge_id);
        edge_nodes.emplace(edge.edge_id, std::move(nodes));
    }
    for (auto& entry : incident_edges) {
        auto& ids = entry.second;
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    }
    for (auto& entry : physical_neighbors) {
        auto& nodes = entry.second;
        std::sort(nodes.begin(), nodes.end());
        nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
    }

    auto compatible = [&](const HotspotTrunkEdge& edge) {
        return edge.active && edge.demand_bearing && edge.reroutable &&
               edge.slot >= 1 && edge.net_id == request.net_id &&
               edge.die == request.die &&
               edge.demand_factor == request.demand_factor &&
               (edge.kind == HotspotTrunkEdgeKind::Wire ||
                edge.kind == HotspotTrunkEdgeKind::Via);
    };
    const auto seed_it = edge_by_id.find(request.seed_edge_id);
    if (seed_it == edge_by_id.end()) {
        result.reject = HotspotTrunkRejectReason::SeedMissing;
        return result;
    }
    if (!compatible(*seed_it->second) ||
        seed_it->second->kind != HotspotTrunkEdgeKind::Wire) {
        result.reject = HotspotTrunkRejectReason::SeedIneligible;
        return result;
    }

    const std::unordered_set<int> protected_nodes(
        request.protected_nodes.begin(), request.protected_nodes.end());
    auto safe_interior = [&](const HotspotTrunkEdge& edge) {
        const auto nodes_it = edge_nodes.find(edge.edge_id);
        if (nodes_it == edge_nodes.end() || nodes_it->second.size() < 2)
            return false;
        const auto& nodes = nodes_it->second;
        for (std::size_t index = 1; index + 1 < nodes.size(); ++index) {
            const int node = nodes[index];
            if (protected_nodes.find(node) != protected_nodes.end())
                return false;
            const auto neighbors_it = physical_neighbors.find(node);
            if (neighbors_it == physical_neighbors.end() ||
                neighbors_it->second.size() != 2)
                return false;
        }
        return true;
    };
    if (!safe_interior(*seed_it->second)) {
        result.reject = HotspotTrunkRejectReason::SeedHasInternalBoundary;
        return result;
    }

    int scope_xmin = std::min(seed_it->second->x0, seed_it->second->x1);
    int scope_xmax = std::max(seed_it->second->x0, seed_it->second->x1);
    int scope_ymin = std::min(seed_it->second->y0, seed_it->second->y1);
    int scope_ymax = std::max(seed_it->second->y0, seed_it->second->y1);
    auto can_include = [&](const HotspotTrunkEdge& edge,
                           std::size_t current_size) {
        if (current_size + 1 >
            static_cast<std::size_t>(request.max_edges))
            return false;
        const int xmin = std::min(scope_xmin, std::min(edge.x0, edge.x1));
        const int xmax = std::max(scope_xmax, std::max(edge.x0, edge.x1));
        const int ymin = std::min(scope_ymin, std::min(edge.y0, edge.y1));
        const int ymax = std::max(scope_ymax, std::max(edge.y0, edge.y1));
        return (request.max_x_span <= 0 ||
                xmax - xmin <= request.max_x_span) &&
               (request.max_y_span <= 0 ||
                ymax - ymin <= request.max_y_span);
    };
    auto include_span = [&](const HotspotTrunkEdge& edge) {
        scope_xmin = std::min(scope_xmin, std::min(edge.x0, edge.x1));
        scope_xmax = std::max(scope_xmax, std::max(edge.x0, edge.x1));
        scope_ymin = std::min(scope_ymin, std::min(edge.y0, edge.y1));
        scope_ymax = std::max(scope_ymax, std::max(edge.y0, edge.y1));
    };

    std::unordered_set<int> included;
    included.reserve(static_cast<std::size_t>(request.max_edges) * 2 + 1);
    included.insert(request.seed_edge_id);
    std::vector<int> queue = {request.seed_edge_id};
    for (std::size_t qi = 0; qi < queue.size(); ++qi) {
        const HotspotTrunkEdge& edge = *edge_by_id.at(queue[qi]);
        const int endpoints[2] = {edge.p0, edge.p1};
        for (int node : endpoints) {
            if (protected_nodes.find(node) != protected_nodes.end())
                continue;
            const auto incident_it = incident_edges.find(node);
            if (incident_it == incident_edges.end()) continue;
            for (int next_id : incident_it->second) {
                if (included.find(next_id) != included.end()) continue;
                const auto next_it = edge_by_id.find(next_id);
                if (next_it == edge_by_id.end()) {
                    result.reject = HotspotTrunkRejectReason::InvalidTopology;
                    return result;
                }
                const HotspotTrunkEdge& next = *next_it->second;
                if (!compatible(next) || !safe_interior(next) ||
                    !can_include(next, included.size()))
                    continue;
                included.insert(next_id);
                include_span(next);
                queue.push_back(next_id);
            }
        }
    }

    result.edge_ids.assign(included.begin(), included.end());
    std::sort(result.edge_ids.begin(), result.edge_ids.end());
    result.ordered_edge_ids = result.edge_ids;
    result.route_slots.reserve(result.edge_ids.size());
    std::unordered_map<int, int> included_degree;
    for (int edge_id : result.edge_ids) {
        const HotspotTrunkEdge& edge = *edge_by_id.at(edge_id);
        result.route_slots.push_back(edge.slot);
        included_degree[edge.p0]++;
        included_degree[edge.p1]++;
    }
    std::sort(result.route_slots.begin(), result.route_slots.end());
    if (std::unique(result.route_slots.begin(), result.route_slots.end()) !=
        result.route_slots.end()) {
        result.reject = HotspotTrunkRejectReason::DuplicateRouteSlot;
        return result;
    }

    for (const auto& entry : included_degree) {
        const int node = entry.first;
        bool retained_side =
            protected_nodes.find(node) != protected_nodes.end();
        const auto incident_it = incident_edges.find(node);
        if (incident_it != incident_edges.end()) {
            int compatible_incident = 0;
            for (int edge_id : incident_it->second) {
                const auto edge_it = edge_by_id.find(edge_id);
                if (edge_it != edge_by_id.end() &&
                    compatible(*edge_it->second))
                    ++compatible_incident;
                if (included.find(edge_id) == included.end())
                    retained_side = true;
            }
            if (compatible_incident > 2) result.branch_node_count++;
        }
        if (retained_side) result.boundary_nodes.push_back(node);
    }
    std::sort(result.boundary_nodes.begin(), result.boundary_nodes.end());
    result.boundary_nodes.erase(
        std::unique(result.boundary_nodes.begin(),
                    result.boundary_nodes.end()),
        result.boundary_nodes.end());
    if (result.boundary_nodes.size() < 2 ||
        result.boundary_nodes.size() >
            static_cast<std::size_t>(request.max_edges + 1)) {
        result.reject = HotspotTrunkRejectReason::InvalidFrontier;
        return result;
    }

    // The canonical route is expected to be a tree.  Reject a cycle here so a
    // later replacement cannot silently remove more than one independent path.
    std::unordered_map<int, int> parent;
    auto find_root = [&](int node) {
        int root = node;
        while (parent[root] != root) root = parent[root];
        while (parent[node] != node) {
            int next = parent[node];
            parent[node] = root;
            node = next;
        }
        return root;
    };
    for (int edge_id : result.edge_ids) {
        const HotspotTrunkEdge& edge = *edge_by_id.at(edge_id);
        if (parent.find(edge.p0) == parent.end()) parent[edge.p0] = edge.p0;
        if (parent.find(edge.p1) == parent.end()) parent[edge.p1] = edge.p1;
        const int root0 = find_root(edge.p0);
        const int root1 = find_root(edge.p1);
        if (root0 == root1) {
            result.reject = HotspotTrunkRejectReason::Cycle;
            return result;
        }
        parent[root1] = root0;
    }

    result.first_frontier = result.boundary_nodes.front();
    result.second_frontier = result.boundary_nodes.back();
    result.first_stop = HotspotTrunkStopReason::Branch;
    result.second_stop = HotspotTrunkStopReason::Branch;
    result.valid = true;
    result.reject = HotspotTrunkRejectReason::None;
    return result;
}

}  // namespace f3dgr

#endif  // F3DGR_HBT_HOTSPOT_TRUNK_EMITTED
#endif  // F3DGR_HBT_HOTSPOT_TRUNK_PART

// Physical HBT search owns its cursor and lease; route publication stays
// with the enclosing Pattern transaction. Parts retain dependency order.
#if defined(F3DGR_HBT_ASSIGNMENT_CANDIDATE_HELPERS_PART)
// Expanded inside graph after the path-delta helpers.
static inline bool paired_hbt_assignment_matches_cpu(
    int net_id,
    int lower_l,
    int lower_x,
    int lower_y,
    int upper_x,
    int upper_y) {
    if (!ENABLE_3D_PAIRED_HBT_ASSIGNMENT) return true;
    if (!three_d_enabled || net_id < 0 || net_id >= NET_NUM) return true;
    if (!isDieCrossingAdjacent(lower_l, lower_l + 1)) return true;
    if (three_d_backend_hbt_reselection_active)
        return isLegalOffsetHBTEdge(lower_l, lower_x, lower_y,
                                    upper_x, upper_y);
    bool matched = false;
    for_each_paired_hbt_scope_edge_cpu(net_id, [&] (
        int,
        const net::HBTEdgeCandidate &cand) {
        if (matched) return;
        if (cand.lower_l != lower_l) return;
        int cand_ux = cand.upper_x >= 0 ? cand.upper_x
                                        : getHBTEdgeUpperX(cand.lower_l, cand.x, cand.y);
        int cand_uy = cand.upper_y >= 0 ? cand.upper_y
                                        : getHBTEdgeUpperY(cand.lower_l, cand.x, cand.y);
        if (cand.x == lower_x && cand.y == lower_y &&
            cand_ux == upper_x && cand_uy == upper_y)
            matched = true;
    });
    return matched;
}

static inline bool path_respects_paired_hbt_assignment_cpu(
    int net_id,
    const vector<int> &path) {
    if (!ENABLE_3D_PAIRED_HBT_ASSIGNMENT || path.size() < 2) return true;
    for (size_t i = 1; i < path.size(); ++i) {
        int a = path[i - 1], b = path[i];
        if (a < 0 || b < 0 || a >= TOTAL_GRID_SIZE || b >= TOTAL_GRID_SIZE) return false;
        GridCoord ca = IDX_decode(a), cb = IDX_decode(b);
        if (ca.l == cb.l) continue;
        int lo = min(ca.l, cb.l), hi = max(ca.l, cb.l);
        if (hi == lo + 1 && isDieCrossingAdjacent(lo, hi)) {
            int lx = ca.l == lo ? ca.x : cb.x;
            int ly = ca.l == lo ? ca.y : cb.y;
            int ux = ca.l == lo ? cb.x : ca.x;
            int uy = ca.l == lo ? cb.y : ca.y;
            if (!paired_hbt_assignment_matches_cpu(net_id, lo, lx, ly, ux, uy))
                return false;
        } else {
            if (ca.x != cb.x || ca.y != cb.y) return false;
            for (int l = lo; l < hi; ++l) {
                if (!isDieCrossingAdjacent(l, l + 1)) continue;
                int ux = getHBTEdgeUpperX(l, ca.x, ca.y);
                int uy = getHBTEdgeUpperY(l, ca.x, ca.y);
                if (!paired_hbt_assignment_matches_cpu(net_id, l, ca.x, ca.y, ux, uy))
                    return false;
            }
        }
    }
    return true;
}

static inline bool route_pairs_respect_paired_hbt_assignment_cpu(
    int net_id,
    const vector<pair<int, int>> &pairs) {
    if (!ENABLE_3D_PAIRED_HBT_ASSIGNMENT || pairs.empty()) return true;
    vector<int> edge_path(2);
    for (const auto &p : pairs) {
        edge_path[0] = p.first;
        edge_path[1] = p.second;
        if (!path_respects_paired_hbt_assignment_cpu(net_id, edge_path))
            return false;
    }
    return true;
}

static inline bool normalize_hbt_candidate_cpu(net::HBTEdgeCandidate &cand) {
    if (cand.lower_l < 0 || cand.lower_l + 1 >= L) return false;
    cand.upper_l = cand.lower_l + 1;
    if (!IDX_in_bounds(cand.lower_l, cand.x, cand.y)) return false;
    if (cand.upper_x < 0 || cand.upper_y < 0) {
        cand.upper_x = getHBTEdgeUpperX(cand.lower_l, cand.x, cand.y);
        cand.upper_y = getHBTEdgeUpperY(cand.lower_l, cand.x, cand.y);
    }
    if (!isLegalOffsetHBTEdge(cand.lower_l, cand.x, cand.y,
                              cand.upper_x, cand.upper_y))
        return false;
    cand.pos2D = XY_KEY(cand.x, cand.y);
    cand.upper_pos2D = XY_KEY(cand.upper_x, cand.upper_y);
    cand.materialize = true;
    return true;
}

static inline int hbt_candidate_site_idx_cpu(const net::HBTEdgeCandidate &cand) {
    if (cand.lower_l < 0 || cand.lower_l >= L) return -1;
    if (!IDX_in_bounds(cand.lower_l, cand.x, cand.y)) return -1;
    return IDX(cand.lower_l, cand.x, cand.y);
}

static inline bool net_uses_hbt_site_cpu(const net &n,
                                         int site_idx,
                                         int skip_edge_idx) {
    if (site_idx < 0) return false;
    for (int i = 0; i < (int)n.selected_hbt_edges.size(); ++i) {
        if (i == skip_edge_idx) continue;
        auto cand = n.selected_hbt_edges[i];
        if (!normalize_hbt_candidate_cpu(cand)) continue;
        if (hbt_candidate_site_idx_cpu(cand) == site_idx) return true;
    }
    return false;
}

#endif  // F3DGR_HBT_ASSIGNMENT_CANDIDATE_HELPERS_PART

#if defined(F3DGR_HBT_PHYSICAL_SEARCH_CONTRACT_PART)
#ifndef F3DGR_HBT_PHYSICAL_SEARCH_CONTRACT_EMITTED
#define F3DGR_HBT_PHYSICAL_SEARCH_CONTRACT_EMITTED
namespace graph {

struct PhysicalHbtScopeDescriptorCpu {
    std::uint64_t edge_stable_id = 0;
    int route_die = -1;
    int borrowed_die = -1;
};
struct PhysicalHbtSearchTelemetrySnapshotCpu {
    std::uint64_t scopes_built = 0;
    std::uint64_t finite_pairs = 0;
    std::uint64_t complete_site_pool_scopes = 0;
    std::uint64_t complete_site_pool_memberships = 0;
    std::uint64_t services = 0;
    std::uint64_t peeks = 0;
    std::uint64_t capacity_rejects = 0;
    std::uint64_t exact_rejects = 0;
    std::uint64_t publication_losers = 0;
    std::uint64_t deadline_defers = 0;
    std::uint64_t signed_identity_passes = 0;
    std::uint64_t signed_identity_mismatches = 0;
    std::uint64_t whole_tree_closure_checks = 0;
    std::uint64_t whole_tree_closure_passes = 0;
    std::array<
        std::uint64_t,
        f3dgr::physical_hbt_replacement::
            wholeTreeTransactionErrorCount()>
        whole_tree_closure_failures{};
    std::uint64_t committed = 0;
    std::array<std::uint64_t, 3> evaluated_by_flow{};
    std::array<std::uint64_t, 3> incumbent_by_flow{};
    std::array<std::uint64_t, 3> committed_by_flow{};
};

}  // namespace graph

#endif  // F3DGR_HBT_PHYSICAL_SEARCH_CONTRACT_EMITTED
#endif  // F3DGR_HBT_PHYSICAL_SEARCH_CONTRACT_PART

#if defined(F3DGR_HBT_PHYSICAL_REPLACEMENT_GATE_PART)
#ifndef F3DGR_HBT_PHYSICAL_REPLACEMENT_GATE_EMITTED
#define F3DGR_HBT_PHYSICAL_REPLACEMENT_GATE_EMITTED
namespace graph {

struct PhysicalHbtReplacementGateCpu {
    bool feasible = false;
    bool signed_image_identity_mismatch = false;
    f3dgr::physical_hbt_replacement::FlowKind flow =
        f3dgr::physical_hbt_replacement::FlowKind::Invalid;
    std::vector<std::pair<int, double>> signed_deltas;
    f3dgr::physical_hbt_replacement::CanonicalSignedPatchDelta
        canonical_signed_delta;
    f3dgr::physical_overflow_trunk::HbtReplacementGate gate;
};

}  // namespace graph

#endif  // F3DGR_HBT_PHYSICAL_REPLACEMENT_GATE_EMITTED
#endif  // F3DGR_HBT_PHYSICAL_REPLACEMENT_GATE_PART

#if defined(F3DGR_HBT_PHYSICAL_SEARCH_STATE_PART)
#ifndef F3DGR_HBT_PHYSICAL_SEARCH_STATE_EMITTED
#define F3DGR_HBT_PHYSICAL_SEARCH_STATE_EMITTED
namespace graph {
namespace physical_overflow_trunk_detail {

struct PhysicalHbtSearchStateCpu {
    bool initialized = false;
    bool failed = false;
    bool domain_exhausted = false;
    bool direct_two_to_zero_complete = false;
    bool pair_lease_outstanding = false;
    bool pair_candidate_awaiting_publication = false;
    // The Physical quality-recovery domain owns one statically best legal
    // directed pair for the single most congested logical edge.  The same
    // exact signed HBT and whole-net gates are used as for the exhaustive
    // cursor, but the declared candidate domain is constant-size per net.
    bool ranked_attachment_domain = false;
    std::uint64_t topology_signature = 0;
    f3dgr::residual_fair_wave::SearchEnvironmentRevision
        environment_revision = 0;
    std::size_t old_hbt_count = 0;
    std::size_t next_scope = 0;
    std::optional<std::size_t> active_scope;
    std::unique_ptr<f3dgr::metal_sharing::CompleteHbtPairSweep>
        active_sweep;
    std::vector<initial_route_detail::SeedNodeCpu> base_nodes;
    std::vector<initial_route_detail::SeedEdgeCpu> base_edges;
    std::vector<PhysicalHbtScopeDescriptorCpu> scopes;
    std::vector<std::pair<int, double>> release_overlay;

    // Production-call-chain telemetry.  These counters are accumulated from
    // actual cursor services, not from domain construction or unit tests.
    std::uint64_t scopes_built = 0;
    std::uint64_t finite_pairs = 0;
    std::uint64_t complete_site_pool_scopes = 0;
    std::uint64_t complete_site_pool_memberships = 0;
    std::uint64_t services = 0;
    std::uint64_t peeks = 0;
    std::uint64_t capacity_rejects = 0;
    std::uint64_t exact_rejects = 0;
    std::uint64_t publication_losers = 0;
    std::uint64_t deadline_defers = 0;
    std::uint64_t signed_identity_passes = 0;
    std::uint64_t signed_identity_mismatches = 0;
    std::uint64_t whole_tree_closure_checks = 0;
    std::uint64_t whole_tree_closure_passes = 0;
    std::array<
        std::uint64_t,
        f3dgr::physical_hbt_replacement::
            wholeTreeTransactionErrorCount()>
        whole_tree_closure_failures{};
    std::uint64_t committed = 0;
    std::array<std::uint64_t, 3> evaluated_by_flow{};
    std::array<std::uint64_t, 3> incumbent_by_flow{};
    std::array<std::uint64_t, 3> committed_by_flow{};
    PhysicalHbtSearchTelemetrySnapshotCpu reported_telemetry;

    bool hasNext() const noexcept {
        if (!initialized || failed || pair_candidate_awaiting_publication)
            return false;
        if (old_hbt_count == 2 && !direct_two_to_zero_complete)
            return true;
        if (pair_lease_outstanding) return true;
        if (active_sweep && active_sweep->hasNext()) return true;
        return next_scope < scopes.size();
    }

    bool completed() const noexcept {
        if (ranked_attachment_domain && initialized && !failed &&
            pair_candidate_awaiting_publication)
            return true;
        return initialized && !failed && !hasNext() &&
               !pair_candidate_awaiting_publication &&
               next_scope >= scopes.size() && !active_sweep;
    }
};

inline PhysicalHbtSearchTelemetrySnapshotCpu
physicalHbtSearchTelemetrySnapshot(
    const PhysicalHbtSearchStateCpu& state) {
    return {state.scopes_built,
            state.finite_pairs,
            state.complete_site_pool_scopes,
            state.complete_site_pool_memberships,
            state.services,
            state.peeks,
            state.capacity_rejects,
            state.exact_rejects,
            state.publication_losers,
            state.deadline_defers,
            state.signed_identity_passes,
            state.signed_identity_mismatches,
            state.whole_tree_closure_checks,
            state.whole_tree_closure_passes,
            state.whole_tree_closure_failures,
            state.committed,
            state.evaluated_by_flow,
            state.incumbent_by_flow,
            state.committed_by_flow};
}

}  // namespace physical_overflow_trunk_detail
}  // namespace graph

#endif  // F3DGR_HBT_PHYSICAL_SEARCH_STATE_EMITTED
#endif  // F3DGR_HBT_PHYSICAL_SEARCH_STATE_PART

#if defined(F3DGR_HBT_PHYSICAL_SEARCH_SERVICE_PART)
#ifndef F3DGR_HBT_PHYSICAL_SEARCH_SERVICE_EMITTED
#define F3DGR_HBT_PHYSICAL_SEARCH_SERVICE_EMITTED
namespace graph {
namespace physical_overflow_trunk_detail {

inline bool initializePhysicalHbtSearch(
    int net_id,
    const NetRouteImageCpu& route,
    const CurrentTreeBuild& logical,
    const std::vector<float>& hbt_demand,
    f3dgr::residual_fair_wave::SearchEnvironmentRevision revision,
    PhysicalHbtSearchStateCpu& state,
    bool ranked_attachment_domain = false) {
    state = {};
    state.ranked_attachment_domain = ranked_attachment_domain;
    state.environment_revision = revision;
    if (!three_d_backend_hbt_reselection_active ||
        !ENABLE_CONTEST_METAL_SHARING_CONTRACT || !three_d_enabled ||
        three_d_layer_to_die == nullptr ||
        three_d_hbt_edge_legal == nullptr ||
        three_d_hbt_edge_capacity == nullptr ||
        hbt_demand.size() < static_cast<std::size_t>(TOTAL_GRID_SIZE) ||
        net_id < 0 || net_id >= static_cast<int>(nets.size()) ||
        contest_presplit_2d_net_cpu(net_id)) {
        state.initialized = true;
        state.domain_exhausted = true;
        state.direct_two_to_zero_complete = true;
        return true;
    }

    const auto old_count = canonicalUnitHbtCount(route.canonical);
    if (!old_count || (*old_count != 0 && *old_count != 2)) {
        state.initialized = true;
        state.domain_exhausted = true;
        state.direct_two_to_zero_complete = true;
        return true;
    }
    state.old_hbt_count = *old_count;
    std::vector<initial_route_detail::SeedNodeCpu> current_nodes;
    std::vector<initial_route_detail::SeedEdgeCpu> current_edges;
    if (!currentLogicalTreeToSeedTopology(
            route, logical, current_nodes, current_edges))
        return false;
    if (*old_count == 2) {
        if (!initial_route_detail::collapseOptionalBorrowedScaffold(
                current_nodes, current_edges,
                state.base_nodes, state.base_edges)) {
            // A mandatory cross-die topology is not the optional 0/2-HBT
            // metal-sharing domain.  Fail closed for this subdomain without
            // invalidating the ordinary Physical router.
            state.initialized = true;
            state.domain_exhausted = true;
            state.direct_two_to_zero_complete = true;
            return true;
        }
    } else {
        state.base_nodes = std::move(current_nodes);
        state.base_edges = std::move(current_edges);
    }
    if (state.base_nodes.empty() ||
        state.base_edges.size() + 1 != state.base_nodes.size())
        return false;
    const int route_die = state.base_nodes.front().die;
    if (route_die < 0 || std::any_of(
            state.base_nodes.begin(), state.base_nodes.end(),
            [&](const auto& node) { return node.die != route_die; })) {
        state.initialized = true;
        state.domain_exhausted = true;
        state.direct_two_to_zero_complete = true;
        return true;
    }

    if (*old_count == 2) {
        int ignored_illegal = 0;
        int ignored_zero_capacity = 0;
        if (!build_route_pairs_hbt_deltas_cpu(
                route.pairs, -1.0, state.release_overlay,
                ignored_illegal, ignored_zero_capacity, net_id))
            return false;
        std::sort(state.release_overlay.begin(),
                  state.release_overlay.end());
    }

    std::set<int> die_domain;
    for (int layer = 0; layer < L; ++layer)
        if (three_d_layer_to_die[layer] >= 0)
            die_domain.insert(three_d_layer_to_die[layer]);
    std::optional<std::uint64_t> ranked_edge;
    if (ranked_attachment_domain) {
        std::map<std::uint64_t, std::size_t> source_units;
        for (const auto& provenance : logical.edge_provenance)
            source_units.emplace(
                provenance.edge_stable_id,
                provenance.source_wire_units.size());
        std::tuple<std::size_t, std::uint64_t> best{0, 0};
        for (const auto& edge : logical.tree.edges) {
            if (!edge.overfull || edge.immutable_connector) continue;
            const auto found = source_units.find(edge.stable_id);
            const std::size_t units = found == source_units.end()
                ? 0 : found->second;
            const auto rank = std::make_tuple(
                units, std::numeric_limits<std::uint64_t>::max() -
                           edge.stable_id);
            if (!ranked_edge || rank > best) {
                ranked_edge = edge.stable_id;
                best = rank;
            }
        }
        if (ranked_edge && std::none_of(
                state.base_edges.begin(), state.base_edges.end(),
                [&](const auto& edge) {
                    return edge.stable_id == *ranked_edge &&
                           !edge.fixed_hbt;
                }))
            ranked_edge.reset();
        if (!ranked_edge) {
            const auto fallback = std::find_if(
                state.base_edges.begin(), state.base_edges.end(),
                [](const auto& edge) { return !edge.fixed_hbt; });
            if (fallback != state.base_edges.end())
                ranked_edge = fallback->stable_id;
        }
    }
    for (const auto& edge : state.base_edges) {
        if (edge.fixed_hbt) continue;
        if (ranked_attachment_domain &&
            (!ranked_edge || edge.stable_id != *ranked_edge))
            continue;
        for (int borrowed_die : die_domain) {
            if (borrowed_die == route_die) continue;
            state.scopes.push_back(
                {edge.stable_id, route_die, borrowed_die});
        }
    }
    std::sort(state.scopes.begin(), state.scopes.end(),
              [](const auto& lhs, const auto& rhs) {
                  return std::tie(lhs.edge_stable_id,
                                  lhs.route_die,
                                  lhs.borrowed_die) <
                         std::tie(rhs.edge_stable_id,
                                  rhs.route_die,
                                  rhs.borrowed_die);
              });
    state.topology_signature = seedTopologySignature(
        state.base_nodes, state.base_edges);
    state.direct_two_to_zero_complete = *old_count != 2;
    state.initialized = true;
    state.domain_exhausted =
        state.direct_two_to_zero_complete && state.scopes.empty();
    return true;
}

inline Stage3CompleteHbtPairCursorBuildCpu buildPhysicalHbtScopeCursor(
    const PhysicalHbtSearchStateCpu& state,
    const PhysicalHbtScopeDescriptorCpu& scope,
    const std::vector<float>& hbt_demand) {
    Stage3CompleteHbtPairCursorBuildCpu failed;
    const auto edge = std::find_if(
        state.base_edges.begin(), state.base_edges.end(),
        [&](const auto& candidate) {
            return candidate.stable_id == scope.edge_stable_id;
        });
    if (edge == state.base_edges.end() || edge->fixed_hbt ||
        edge->a < 0 || edge->b < 0 ||
        edge->a >= static_cast<int>(state.base_nodes.size()) ||
        edge->b >= static_cast<int>(state.base_nodes.size()))
        return failed;
    const int edge_id = static_cast<int>(
        std::distance(state.base_edges.begin(), edge));
    const auto regions = initial_route_detail::cutComponentAttachmentRegions(
        state.base_nodes, state.base_edges, edge_id);
    if (!regions.valid) return failed;
    const auto& first = state.base_nodes[edge->a];
    const auto& second = state.base_nodes[edge->b];
    if (first.die != scope.route_die || second.die != scope.route_die ||
        !IDX_in_bounds(first.seed_layer, first.x, first.y) ||
        !IDX_in_bounds(second.seed_layer, second.x, second.y))
        return failed;
    return stage3_build_complete_optimal_region_hbt_pair_cursor_cpu(
        {IDX(first.seed_layer, first.x, first.y)},
        {IDX(second.seed_layer, second.x, second.y)},
        scope.route_die, scope.borrowed_die, hbt_demand,
        &regions.first, &regions.second,
        state.release_overlay.empty() ? nullptr : &state.release_overlay,
        1.0, true);
}

inline bool observePhysicalHbtEnvironmentRevision(
    PhysicalHbtSearchStateCpu& state,
    f3dgr::residual_fair_wave::SearchEnvironmentRevision revision) {
    if (!state.initialized || state.failed ||
        revision < state.environment_revision)
        return false;
    state.environment_revision = revision;
    return !state.active_sweep ||
        state.active_sweep->observeEnvironmentRevision(revision);
}

inline bool ensurePhysicalHbtActiveSweep(
    PhysicalHbtSearchStateCpu& state,
    const std::vector<float>& hbt_demand) {
    if (!state.initialized || state.failed ||
        state.pair_candidate_awaiting_publication)
        return false;
    while (state.next_scope < state.scopes.size()) {
        const std::size_t scope_index = state.next_scope;
        const auto& descriptor = state.scopes[scope_index];
        if (!state.active_sweep) {
            auto built = buildPhysicalHbtScopeCursor(
                state, descriptor, hbt_demand);
            if (!built.valid()) {
                ++state.next_scope;
                ++state.exact_rejects;
                continue;
            }
            const std::uint64_t pairs = state.ranked_attachment_domain
                ? std::uint64_t{1} : built.cursor.pairCount();
            const std::uint64_t site_memberships =
                static_cast<std::uint64_t>(built.complete_site_count);
            if (!f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
                    state.finite_pairs, pairs) ||
                !f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
                    state.scopes_built) ||
                !f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
                    state.complete_site_pool_scopes) ||
                !f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
                    state.complete_site_pool_memberships,
                    site_memberships)) {
                state.failed = true;
                return false;
            }
            state.active_scope = scope_index;
            state.active_sweep = std::make_unique<
                f3dgr::metal_sharing::CompleteHbtPairSweep>(
                    std::move(built.cursor), state.environment_revision);
            if (!state.active_sweep->valid()) {
                state.failed = true;
                return false;
            }
        }
        if (!state.active_scope || *state.active_scope != scope_index ||
            !state.active_sweep->valid()) {
            state.failed = true;
            return false;
        }
        if (state.active_sweep->hasNext()) return true;
        if (state.active_sweep->needsRevisionRefresh()) {
            auto rebuilt = buildPhysicalHbtScopeCursor(
                state, descriptor, hbt_demand);
            if (!rebuilt.valid() ||
                !state.active_sweep->refreshExhaustedRevisionDomain(
                    std::move(rebuilt.cursor), state.environment_revision)) {
                state.failed = true;
                return false;
            }
            if (state.active_sweep->hasNext()) return true;
        }
        if (!state.active_sweep->stableComplete()) {
            state.failed = true;
            return false;
        }
        state.active_sweep.reset();
        state.active_scope.reset();
        ++state.next_scope;
    }
    state.domain_exhausted = state.direct_two_to_zero_complete;
    return false;
}

inline bool finishPhysicalHbtPairLease(
    PhysicalHbtSearchStateCpu& state,
    f3dgr::physical_hbt_replacement::LeaseClosure closure,
    bool retain_ranked_domain = false) {
    if (!state.active_sweep || !state.pair_lease_outstanding ||
        !state.active_sweep->hasOutstandingPeek())
        return false;
    if (!f3dgr::physical_hbt_replacement::leaseMayAcknowledge(closure)) {
        if (closure ==
                f3dgr::physical_hbt_replacement::LeaseClosure::Deadline ||
            closure ==
                f3dgr::physical_hbt_replacement::LeaseClosure::Cancelled) {
            return f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
                state.deadline_defers);
        }
        return true;
    }
    using Outcome =
        f3dgr::metal_sharing::CompleteHbtPairEvaluationOutcome;
    const Outcome outcome = closure ==
            f3dgr::physical_hbt_replacement::LeaseClosure::EpochCommitted
        ? Outcome::Accepted : Outcome::Rejected;
    if (!state.active_sweep->finishCurrentPair(outcome)) {
        state.failed = true;
        return false;
    }
    state.pair_lease_outstanding = false;
    state.pair_candidate_awaiting_publication = false;
    if (state.ranked_attachment_domain && !retain_ranked_domain) {
        state.active_sweep.reset();
        state.active_scope.reset();
        state.next_scope = state.scopes.size();
        state.domain_exhausted = state.direct_two_to_zero_complete;
    }
    if (closure ==
        f3dgr::physical_hbt_replacement::LeaseClosure::PublicationLost)
        return f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
            state.publication_losers);
    return true;
}

inline PhysicalHbtReplacementGateCpu buildPhysicalHbtReplacementGate(
    int net_id,
    const std::vector<std::pair<int, int>>& before_pairs,
    const std::vector<std::pair<int, int>>& after_pairs,
    const CanonicalImage& before_image,
    const CanonicalImage& after_image,
    const std::vector<float>& hbt_demand) {
    PhysicalHbtReplacementGateCpu result;
    const auto before_count = canonicalUnitHbtCount(before_image);
    const auto after_count = canonicalUnitHbtCount(after_image);
    if (!before_count || !after_count) return result;
    result.flow = f3dgr::physical_hbt_replacement::classifyFlow(
        *before_count, *after_count);
    if (result.flow ==
        f3dgr::physical_hbt_replacement::FlowKind::Invalid)
        return result;

    int illegal_add_steps = 0;
    int zero_capacity_add_steps = 0;
    if (!build_hbt_replacement_resource_deltas_cpu(
            before_pairs, after_pairs, 1.0, result.signed_deltas,
            illegal_add_steps, zero_capacity_add_steps, net_id) ||
        illegal_add_steps != 0 || zero_capacity_add_steps != 0 ||
        three_d_hbt_edge_legal == nullptr ||
        three_d_hbt_edge_capacity == nullptr ||
        hbt_demand.size() < static_cast<std::size_t>(TOTAL_GRID_SIZE))
        return result;
    std::sort(result.signed_deltas.begin(),
              result.signed_deltas.end(),
              [](const auto& lhs, const auto& rhs) {
                  return lhs.first < rhs.first;
              });

    // Close the route-pair adapter against the canonical complete-net image
    // before using either as commit authority.  The structural pool, the
    // early capacity gate and applyCanonicalDifference must all name the same
    // signed physical site patch; a net-zero reused site may be omitted by the
    // canonical difference and is normalized away on both sides.
    const auto image_difference =
        f3dgr::canonical_net::canonicalDifference(
            before_image, after_image);
    if (!image_difference.valid) return result;
    std::vector<std::pair<int, double>> image_signed_deltas;
    image_signed_deltas.reserve(
        image_difference.hbt_demand_changes.size());
    for (const auto& entry :
         image_difference.hbt_demand_changes) {
        const int index = canonicalHbtResourceIndex(entry.first);
        const double delta = entry.second.after - entry.second.before;
        if (index < 0 || !std::isfinite(delta)) return result;
        image_signed_deltas.push_back({index, delta});
    }
    f3dgr::physical_hbt_replacement::CanonicalSignedPatchDelta
        image_canonical_delta;
    if (!f3dgr::physical_hbt_replacement::canonicalizeSignedPatchDelta(
            result.signed_deltas, result.canonical_signed_delta) ||
        !f3dgr::physical_hbt_replacement::canonicalizeSignedPatchDelta(
            image_signed_deltas, image_canonical_delta))
        return result;
    if (!f3dgr::physical_hbt_replacement::sameCanonicalSignedPatchDelta(
            result.canonical_signed_delta,
            image_canonical_delta)) {
        result.signed_image_identity_mismatch = true;
        return result;
    }

    std::map<int, f3dgr::physical_hbt_replacement::SiteSnapshot>
        current_sites;
    for (const auto& delta : result.signed_deltas) {
        if (delta.first < 0 || delta.first >= TOTAL_GRID_SIZE ||
            !std::isfinite(delta.second))
            return {};
        if (current_sites.count(delta.first) != 0) continue;
        const double demand_value =
            static_cast<double>(hbt_demand[delta.first]);
        const double capacity_value =
            static_cast<double>(three_d_hbt_edge_capacity[delta.first]);
        current_sites.emplace(
            delta.first,
            f3dgr::physical_hbt_replacement::SiteSnapshot{
                demand_value, capacity_value,
                three_d_hbt_edge_legal[delta.first] != 0});
    }
    const auto exact_patch =
        f3dgr::physical_hbt_replacement::evaluateSignedPatch(
            result.signed_deltas, current_sites);
    const HbtSignedReplacementFeasibilityCpu physical_gate =
        hbt_signed_replacement_feasibility_current_cpu(
            result.signed_deltas, hbt_demand);
    if (!exact_patch.valid() || !exact_patch.feasible ||
        !physical_gate.valid_input || !physical_gate.feasible)
        return result;
    const double units_delta = hbt_resource_units_delta_cpu(
        result.signed_deltas, hbt_demand);
    const double units_scale = std::max(
        1.0, std::max(std::fabs(units_delta),
                      std::fabs(exact_patch.units_delta)));
    if (!std::isfinite(units_delta) ||
        std::fabs(units_delta - exact_patch.units_delta) >
            1.0e-9 * units_scale)
        return result;
    const double used_before = currentHbtUsedUnits(hbt_demand);
    const double hinge = f3dgr::routingHbtOfficialExcessDelta(
        used_before, static_cast<double>(three_d_hbt_total),
        units_delta);
    if (!std::isfinite(used_before) || !std::isfinite(hinge))
        return result;

    result.gate.authorize_change = true;
    result.gate.legal = true;
    result.gate.capacity_feasible = true;
    result.gate.official_hbt_hinge_delta = hinge;
    result.feasible = true;
    return result;
}

template <typename DeadlineReached>
inline PhysicalHbtServiceResultCpu servicePhysicalHbtCandidate(
    int net_id,
    const NetRouteImageCpu& route,
    const std::vector<float>& demand_cpu,
    const std::vector<float>& capacity_cpu,
    const std::vector<float>& hbt_demand_cpu,
    const std::vector<float>& via_demand_cpu,
    const std::vector<double>& fixed_pin_access_pressure,
    RsmtPhysicalLayerDemandContextCpu& net_ripped_context,
    bool history_price_available,
    PhysicalHbtSearchStateCpu& search,
    AcceptedCandidateCpu& incumbent,
    double before_wirelength,
    DeadlineReached deadline_reached,
    const CanonicalRouteGraphCpu* route_graph_snapshot = nullptr,
    f3dgr::incremental_physical_frontier::ResourceFootprint*
        dependency_footprint = nullptr) {
    PhysicalHbtServiceResultCpu result;
    auto add_work = [&](std::uint64_t amount) {
        if (!f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
                result.work_units, amount)) {
            search.failed = true;
            result.status = PhysicalHbtServiceStatusCpu::Fatal;
            return false;
        }
        return true;
    };
    auto record = [&](std::uint64_t& counter,
                      std::uint64_t amount = 1) {
        if (f3dgr::physical_overflow_trunk::checkedTelemetryAdd(
                counter, amount))
            return true;
        search.failed = true;
        result.status = PhysicalHbtServiceStatusCpu::Fatal;
        return false;
    };
    auto deadline_result = [&]() {
        if (search.pair_lease_outstanding) {
            if (!finishPhysicalHbtPairLease(
                    search,
                    f3dgr::physical_hbt_replacement::LeaseClosure::
                        Deadline)) {
                search.failed = true;
                result.status = PhysicalHbtServiceStatusCpu::Fatal;
                return result;
            }
        } else if (!record(search.deadline_defers)) {
            return result;
        }
        result.status = PhysicalHbtServiceStatusCpu::Deadline;
        return result;
    };
    auto reject_complete = [&](bool capacity_reject = false) {
        if (capacity_reject && !record(search.capacity_rejects))
            return result;
        if (!record(search.exact_rejects)) return result;
        if (search.pair_lease_outstanding &&
            !finishPhysicalHbtPairLease(
                search,
                f3dgr::physical_hbt_replacement::LeaseClosure::
                    ExactRejected,
                capacity_reject && search.ranked_attachment_domain)) {
            search.failed = true;
            result.status = PhysicalHbtServiceStatusCpu::Fatal;
            return result;
        }
        result.status = PhysicalHbtServiceStatusCpu::Complete;
        return result;
    };

    if (!search.initialized || search.failed || !search.hasNext())
        return result;
    if (!record(search.services)) return result;

    using Flow = f3dgr::physical_hbt_replacement::FlowKind;
    Flow flow = Flow::Invalid;
    bool direct_candidate = false;
    std::optional<
        f3dgr::physical_hbt_replacement::CanonicalSignedPatchDelta>
        leased_signed_patch;
    std::vector<initial_route_detail::SeedNodeCpu> candidate_nodes;
    std::vector<initial_route_detail::SeedEdgeCpu> candidate_edges;

    if (search.old_hbt_count == 2 &&
        !search.direct_two_to_zero_complete) {
        direct_candidate = true;
        flow = Flow::TwoToZero;
        candidate_nodes = search.base_nodes;
        candidate_edges = search.base_edges;
    } else {
        if (!ensurePhysicalHbtActiveSweep(search, hbt_demand_cpu)) {
            if (search.failed) {
                result.status = PhysicalHbtServiceStatusCpu::Fatal;
                return result;
            }
            result.status = PhysicalHbtServiceStatusCpu::NoWork;
            return result;
        }
        if (!search.active_sweep || !search.active_scope) {
            search.failed = true;
            result.status = PhysicalHbtServiceStatusCpu::Fatal;
            return result;
        }
        const auto identity = search.active_sweep->peek();
        if (!identity) {
            search.failed = true;
            result.status = PhysicalHbtServiceStatusCpu::Fatal;
            return result;
        }
        search.pair_lease_outstanding = true;
        if (!record(search.peeks)) return result;
        flow = search.old_hbt_count == 0
            ? Flow::ZeroToTwo : Flow::TwoToTwo;

        // Dynamic occupancy is sampled after peek.  The old pair is released
        // in the same signed vector, so a capacity-1 site may be reused by
        // this replacement.  No demand was reserved while building the pool.
        std::vector<std::pair<int, double>> signed_site_delta =
            search.release_overlay;
        for (const auto* site : {&identity->entry_site,
                                 &identity->exit_site}) {
            if (site->stable_site_id == 0 ||
                site->stable_site_id >
                    static_cast<std::uint64_t>(TOTAL_GRID_SIZE))
                return reject_complete(true);
            signed_site_delta.push_back({
                static_cast<int>(site->stable_site_id - 1), 1.0});
        }
        std::map<int, f3dgr::physical_hbt_replacement::SiteSnapshot>
            current_sites;
        for (const auto& delta : signed_site_delta) {
            if (delta.first < 0 || delta.first >= TOTAL_GRID_SIZE ||
                !std::isfinite(delta.second) ||
                three_d_hbt_edge_legal == nullptr ||
                three_d_hbt_edge_capacity == nullptr)
                return reject_complete(true);
            current_sites.emplace(
                delta.first,
                f3dgr::physical_hbt_replacement::SiteSnapshot{
                    static_cast<double>(hbt_demand_cpu[delta.first]),
                    static_cast<double>(
                        three_d_hbt_edge_capacity[delta.first]),
                    three_d_hbt_edge_legal[delta.first] != 0});
        }
        const auto post_peek =
            f3dgr::physical_hbt_replacement::evaluateSignedPatch(
                signed_site_delta, current_sites);
        const auto physical_post_peek =
            hbt_signed_replacement_feasibility_current_cpu(
                signed_site_delta, hbt_demand_cpu);
        if (!post_peek.valid() || !post_peek.feasible ||
            !physical_post_peek.valid_input ||
            !physical_post_peek.feasible)
            return reject_complete(true);
        f3dgr::physical_hbt_replacement::CanonicalSignedPatchDelta
            canonical_lease_delta;
        if (!f3dgr::physical_hbt_replacement::
                canonicalizeSignedPatchDelta(
                    signed_site_delta, canonical_lease_delta))
            return reject_complete();
        leased_signed_patch.emplace(
            std::move(canonical_lease_delta));

        std::vector<Stage3PairedHbtTransferAnchorCpu> anchors;
        const auto& descriptor = search.scopes[*search.active_scope];
        if (!stage3_complete_hbt_pair_to_bound_anchors_cpu(
                *identity, descriptor.route_die,
                descriptor.borrowed_die, anchors) ||
            anchors.size() != 2)
            return reject_complete();
        const auto edge = std::find_if(
            search.base_edges.begin(), search.base_edges.end(),
            [&](const auto& candidate) {
                return candidate.stable_id == descriptor.edge_stable_id;
            });
        if (edge == search.base_edges.end())
            return reject_complete();
        const int edge_id = static_cast<int>(
            std::distance(search.base_edges.begin(), edge));
        auto scaffold = initial_route_detail::buildBorrowedScaffold(
            search.base_nodes, search.base_edges, edge_id,
            anchors[0], anchors[1]);
        if (!scaffold.valid) return reject_complete();
        candidate_nodes = std::move(scaffold.nodes);
        candidate_edges = std::move(scaffold.edges);
    }

    const std::size_t flow_index =
        f3dgr::physical_hbt_replacement::flowIndex(flow);
    if (flow_index >= search.evaluated_by_flow.size())
        return reject_complete();
    if (!record(search.evaluated_by_flow[flow_index])) return result;
    if (!add_work(candidate_nodes.size()) ||
        !add_work(candidate_edges.size()))
        return result;
    if (deadline_reached()) return deadline_result();

    std::vector<std::pair<int, int>> candidate_pairs;
    std::vector<std::vector<int>> selected_paths;
    initial_route_detail::ResourceUnionCpu observed_search_resources;
    WholeNetInitialRouteBuildStatsCpu build_stats;
    const auto quiet = [](const char*, const char*, auto...) {
        return false;
    };
    bool cancelled = false;
    auto cancel = [&]() {
        if (cancelled) return true;
        cancelled = deadline_reached();
        return cancelled;
    };
    const bool solved = solve_whole_net_seed_topology_cpu(
        candidate_nodes, candidate_edges, &net_ripped_context, net_id,
        candidate_pairs, selected_paths, build_stats, quiet,
        initial_planar_scaffold_mode_cpu() == "evidence_dag"
            ? InitialPlanarScaffoldDomainCpu::EvidenceDag
            : InitialPlanarScaffoldDomainCpu::Compact,
        cancel, true,
        dependency_footprint != nullptr
            ? &observed_search_resources : nullptr);
    if (dependency_footprint != nullptr &&
        !appendObservedSearchDependencyFootprint(
            observed_search_resources, *dependency_footprint)) {
        search.failed = true;
        result.status = PhysicalHbtServiceStatusCpu::Fatal;
        return result;
    }
    const auto& solver_work = build_stats.solver_work;
    for (std::uint64_t units : {
             solver_work.validation_steps,
             solver_work.state_expansions,
             solver_work.arc_relaxations,
             solver_work.interval_evaluations,
             solver_work.objective_evaluations,
             solver_work.traceback_steps,
             build_stats.materializer_validation_steps,
             build_stats.candidate_arc_score_evaluations,
             build_stats.materializer_traceback_steps})
        if (!add_work(units)) return result;
    if (solver_work.saturated || build_stats.materializer_work_saturated) {
        search.failed = true;
        result.status = PhysicalHbtServiceStatusCpu::Fatal;
        return result;
    }
    if (cancelled) return deadline_result();
    if (!solved || !appendSeedFixedHbtConnections(
            candidate_nodes, candidate_edges, candidate_pairs) ||
        !canonicalizeMaterializedCandidatePairs(net_id, candidate_pairs)) {
        if (direct_candidate) search.direct_two_to_zero_complete = true;
        return reject_complete();
    }
    if (!add_work(candidate_pairs.size())) return result;

    const auto topology = gateAndNormalizeCandidateTopology(
        net_id, route, demand_cpu, capacity_cpu,
        net_ripped_context, candidate_pairs, cancel,
        route_graph_snapshot);
    if (!add_work(topology.normalization_work_units)) return result;
    if (cancelled || topology.normalization_cancelled)
        return deadline_result();
    if (!topology.feasible) {
        if (direct_candidate) search.direct_two_to_zero_complete = true;
        return reject_complete();
    }

    CanonicalImage after_image;
    if (!build_canonical_net_resource_image_from_pairs_cpu(
            candidate_pairs, net_id, after_image)) {
        if (direct_candidate) search.direct_two_to_zero_complete = true;
        return reject_complete();
    }
    if (dependency_footprint != nullptr &&
        !appendCanonicalDifferenceDependencyFootprint(
            route.canonical, after_image, *dependency_footprint)) {
        search.failed = true;
        result.status = PhysicalHbtServiceStatusCpu::Fatal;
        return result;
    }
    const auto hbt_gate = buildPhysicalHbtReplacementGate(
        net_id, route.pairs, candidate_pairs,
        route.canonical, after_image, hbt_demand_cpu);
    if (!hbt_gate.feasible || hbt_gate.flow != flow) {
        if (hbt_gate.signed_image_identity_mismatch &&
            !record(search.signed_identity_mismatches))
            return result;
        if (direct_candidate) search.direct_two_to_zero_complete = true;
        return reject_complete(
            !hbt_gate.signed_image_identity_mismatch);
    }
    const bool leased_identity_closed = direct_candidate ||
        (leased_signed_patch.has_value() &&
         f3dgr::physical_hbt_replacement::
             sameCanonicalSignedPatchDelta(
                 *leased_signed_patch,
                 hbt_gate.canonical_signed_delta));
    if (!leased_identity_closed) {
        if (!record(search.signed_identity_mismatches)) return result;
        if (direct_candidate) search.direct_two_to_zero_complete = true;
        return reject_complete();
    }
    if (!record(search.signed_identity_passes)) return result;
    f3dgr::canonical_net::AuthoritativeWireResourceMap authoritative;
    const bool authority_ok =
        build_authoritative_wire_state_for_replacement_cpu(
            route.canonical, after_image, demand_cpu, capacity_cpu,
            authoritative);
    const double after_wirelength =
        canonical_net_wirelength_dbu_cpu(after_image);
    double landing_shadow_delta = 0.0;
    double history_price_delta = 0.0;
    double wire_history_price_delta = 0.0;
    double access_history_price_delta = 0.0;
    double via_history_price_delta = 0.0;
    const bool exact_ok = authority_ok &&
        std::isfinite(after_wirelength) &&
        canonicalViaLandingShadowDelta(
            route.canonical, after_image, net_ripped_context,
            landing_shadow_delta) &&
        canonicalNegotiatedHistoryDelta(
            route.canonical, after_image, net_ripped_context,
            history_price_delta, nullptr,
            &wire_history_price_delta,
            &access_history_price_delta,
            &via_history_price_delta);
    const auto canonical_difference =
        f3dgr::canonical_net::canonicalDifference(
            route.canonical, after_image);
    const auto physical_after_image_preflight =
        preflightCanonicalPhysicalAfterImage(
            canonical_difference, demand_cpu, via_demand_cpu,
            hbt_demand_cpu);
    f3dgr::physical_hbt_replacement::WholeTreeTransactionEvidence
        transaction_evidence;
    transaction_evidence.flow = flow;
    transaction_evidence.seed_node_count = candidate_nodes.size();
    transaction_evidence.seed_edge_count = candidate_edges.size();
    transaction_evidence.physical_route_pair_count =
        candidate_pairs.size();
    transaction_evidence.physical_geometry_materialized = solved;
    transaction_evidence.layer_assignment_materialized = solved;
    transaction_evidence.canonical_wire_image_available =
        after_image.valid();
    transaction_evidence.canonical_ordinary_via_image_available =
        after_image.valid();
    transaction_evidence.canonical_hbt_image_available =
        after_image.valid();
    transaction_evidence.connected_acyclic_topology = topology.feasible;
    transaction_evidence.contest_hbt_contract_satisfied =
        topology.feasible;
    transaction_evidence.wire_after_image_preflight =
        physical_after_image_preflight.wire;
    transaction_evidence.ordinary_via_after_image_preflight =
        physical_after_image_preflight.ordinary_via;
    transaction_evidence.hbt_after_image_preflight =
        physical_after_image_preflight.hbt;
    transaction_evidence.signed_hbt_identity_closed =
        leased_identity_closed;
    transaction_evidence.official_hbt_hinge_delta =
        hbt_gate.gate.official_hbt_hinge_delta;
    const auto transaction_closure =
        f3dgr::physical_hbt_replacement::closeWholeTreeTransaction(
            transaction_evidence);
    if (!record(search.whole_tree_closure_checks)) return result;
    if (transaction_closure.closed) {
        if (!record(search.whole_tree_closure_passes)) return result;
    } else {
        const std::size_t error_index = static_cast<std::size_t>(
            transaction_closure.error);
        if (error_index >=
                search.whole_tree_closure_failures.size() ||
            !record(search.whole_tree_closure_failures[error_index]))
            return result;
    }
    const auto stable_id = semanticRouteStableId(net_id, candidate_pairs);
    if (deadline_reached()) return deadline_result();
    if (!exact_ok || !physical_after_image_preflight.valid() ||
        !transaction_closure.closed || !stable_id) {
        if (direct_candidate) search.direct_two_to_zero_complete = true;
        return reject_complete();
    }
    auto evaluation =
        f3dgr::physical_overflow_trunk::evaluateWholeNetCandidate(
            route.canonical, after_image, authoritative,
            before_wirelength, after_wirelength, true,
            f3dgr::physical_overflow_trunk::
                routePairCountFitsSerializedCapacity(
                    route.route_capacity, candidate_pairs.size()),
            *stable_id, history_price_delta, landing_shadow_delta,
            hbt_gate.gate);
    if (evaluation.feasible) {
        evaluation.key.negotiated_wire_history_price_delta =
            wire_history_price_delta;
        evaluation.key.negotiated_access_history_price_delta =
            access_history_price_delta;
        evaluation.key.negotiated_via_history_price_delta =
            via_history_price_delta;
    }
    std::vector<std::pair<int, double>> access_wire_deltas;
    std::vector<std::pair<int, double>> access_via_deltas;
    const bool access_delta_built = evaluation.feasible &&
        append_canonical_wire_replacement_deltas_cpu(
            evaluation.difference, access_wire_deltas) &&
        append_canonical_ordinary_via_replacement_deltas_cpu(
            evaluation.difference, access_via_deltas);
    const f3dgr::PhysicalAccessTypedDelta access_delta =
        access_delta_built
        ? evaluate_physical_access_marginal_delta_cpu(
              access_wire_deltas, access_via_deltas, demand_cpu,
              capacity_cpu, via_demand_cpu,
              fixed_pin_access_pressure)
        : f3dgr::PhysicalAccessTypedDelta{};
    if (evaluation.feasible && f3dgr::routing_objective::config().enabled) {
        double timing_ps = 0.0;
        const auto& td_cfg = ::f3dgr::td::palaTiming();
        const int original = nets[net_id].original_net_id;
        if (td_cfg.maze_delta_loss && original >= 0)
            timing_ps = td_cfg.maze_delta_loss(
                original, route.pairs, candidate_pairs);
        evaluation.key.objective_delta_um =
            initial_route_detail::canonicalReplacementCostUm(
                route.canonical, after_image, net_ripped_context,
                evaluation.key.official_hbt_hinge_delta, timing_ps);
    }
    const auto working = evaluation.feasible && access_delta.valid
        ? f3dgr::physical_overflow_trunk::evaluateRoutingWorkingMove(
              evaluation.key, history_price_available,
              access_delta.valid &&
                  (f3dgr::routing_objective::config().enabled ||
                   physicalPatternWirelengthEfficiencyGate(
                       evaluation.key)))
        : f3dgr::negotiated_routing::WorkingMoveDecision{};
    if (deadline_reached()) return deadline_result();
    if (direct_candidate) {
        search.direct_two_to_zero_complete = true;
        if (search.ranked_attachment_domain) {
            search.scopes.clear();
            search.next_scope = 0;
            search.active_scope.reset();
            search.active_sweep.reset();
            search.domain_exhausted = true;
        }
    }
    if (!evaluation.feasible || !working.accepted)
        return reject_complete();

    const bool compact_hbt_alternative =
        !f3dgr::routing_objective::config().enabled && incumbent.feasible &&
        wirelengthRecoveringPhysicalAlternativeBetter(
            evaluation.key, incumbent.evaluation.key);
    const bool better = !incumbent.feasible || compact_hbt_alternative ||
        f3dgr::physical_overflow_trunk::
            completeWorkingPhysicalCandidateLessForOrdering(
                working, evaluation.key, candidate_pairs, {},
                incumbent.working_decision, incumbent.evaluation.key,
                incumbent.pairs, incumbent.scaffold_placements);
    if (!better) {
        if (search.pair_lease_outstanding &&
            !finishPhysicalHbtPairLease(
                search,
                f3dgr::physical_hbt_replacement::LeaseClosure::
                    PublicationLost)) {
            result.status = PhysicalHbtServiceStatusCpu::Fatal;
            return result;
        }
        result.status = PhysicalHbtServiceStatusCpu::Complete;
        return result;
    }
    if (incumbent.owns_hbt_pair_lease &&
        !finishPhysicalHbtPairLease(
            search,
            f3dgr::physical_hbt_replacement::LeaseClosure::
                PublicationLost)) {
        result.status = PhysicalHbtServiceStatusCpu::Fatal;
        return result;
    }
    incumbent = {};
    incumbent.feasible = true;
    incumbent.pairs = std::move(candidate_pairs);
    incumbent.image = std::move(after_image);
    incumbent.evaluation = std::move(evaluation);
    incumbent.working_decision = working;
    incumbent.hbt_flow = flow;
    incumbent.hbt_signed_patch = hbt_gate.canonical_signed_delta;
    incumbent.owns_hbt_pair_lease = search.pair_lease_outstanding;
    search.pair_candidate_awaiting_publication =
        incumbent.owns_hbt_pair_lease;
    if (!record(search.incumbent_by_flow[flow_index])) return result;
    result.status = PhysicalHbtServiceStatusCpu::Complete;
    return result;
}

}  // namespace physical_overflow_trunk_detail
}  // namespace graph

#endif  // F3DGR_HBT_PHYSICAL_SEARCH_SERVICE_EMITTED
#endif  // F3DGR_HBT_PHYSICAL_SEARCH_SERVICE_PART

#if !defined(F3DGR_HBT_BODY_EMITTED) && \
    !defined(F3DGR_HBT_HOTSPOT_TRUNK_PART) && \
    !defined(F3DGR_HBT_CURSORS_PART) && \
    !defined(F3DGR_HBT_FIXED_CONNECTIVITY_PART) && \
    !defined(F3DGR_HBT_PHYSICAL_SEARCH_CONTRACT_PART) && \
    !defined(F3DGR_HBT_PHYSICAL_REPLACEMENT_GATE_PART) && \
    !defined(F3DGR_HBT_PHYSICAL_SEARCH_STATE_PART) && \
    !defined(F3DGR_HBT_PHYSICAL_SEARCH_SERVICE_PART) && \
    !defined(F3DGR_HBT_ASSIGNMENT_CANDIDATE_HELPERS_PART) && \
    !defined(F3DGR_HBT_GRID_TRANSITION_PART) && \
    !defined(F3DGR_HBT_ASSIGNMENT_SCOPE_OBSERVATION_PART) && \
    !defined(F3DGR_HBT_STAGE3_PAIR_SCOPE_PART) && \
    (!defined(F3DGR_HBT_NESTED_MODEL) || \
     defined(F3DGR_HBT_INTERNAL_INCLUDE))
#define F3DGR_HBT_BODY_EMITTED
// HBT 资格策略边界：这里只读取规范 net 元数据，不搜索 site，也不修改
// transaction、资源需求或占用表；这些可变状态仍由原 routing owner 管理。
namespace graph {

static inline bool contest_presplit_2d_net_cpu(int net_id) {
    if (net_id < 0 || net_id >= (int)nets.size()) return false;
    int db_net_id = nets[net_id].original_net_id;
    if (db_net_id < 0 || db_net_id >= (int)db::nets.size()) return false;
    return db::nets[db_net_id].input_is_presplit;
}

static inline bool contest_single_die_metal_sharing_net_cpu(int net_id) {
    if (f3dgr::pin3dNoSharing()) return false;
    if (!ENABLE_CONTEST_METAL_SHARING_CONTRACT ||
        net_id < 0 || net_id >= (int)nets.size())
        return false;
    return nets[net_id].input_die >= 0 &&
           !contest_presplit_2d_net_cpu(net_id);
}

// Match the typed output contract before scheduling an HBT search. The
// caller still requires an exact hotspot, a legal site and whole-net 0-or-2
// topology; fixed input boundary nets cannot acquire a second sharing split.
static inline bool contest_hotspot_metal_sharing_net_cpu(int net_id) {
    if (f3dgr::pin3dNoSharing()) return false;
    return ENABLE_CONTEST_METAL_SHARING_CONTRACT &&
           net_id >= 0 && net_id < (int)nets.size() &&
           !contest_presplit_2d_net_cpu(net_id);
}

}  // namespace graph

#include <string>

// 物理 HBT transaction 的稳定失败原因。materializer 仍拥有计数器和回滚
// 策略；本文件只负责无副作用的原因分类，不改变失败路径。
namespace graph {

enum class HbtPhysicalFailureReason : unsigned char {
    PairIncomplete = 0,
    HomeAttachmentMissing,
    BorrowedAttachmentMissing,
    EmptyLayerProfile,
    EndpointMismatch,
    CyclePruned,
    DisconnectedPinComponent
};

static inline HbtPhysicalFailureReason classify_hbt_physical_failure(
    const char *reason) {
    if (reason == nullptr) return HbtPhysicalFailureReason::PairIncomplete;
    const std::string value(reason);
    if (value == "home_attachment_missing")
        return HbtPhysicalFailureReason::HomeAttachmentMissing;
    if (value == "borrowed_attachment_missing")
        return HbtPhysicalFailureReason::BorrowedAttachmentMissing;
    if (value == "empty_layer_profile")
        return HbtPhysicalFailureReason::EmptyLayerProfile;
    if (value == "endpoint_mismatch")
        return HbtPhysicalFailureReason::EndpointMismatch;
    if (value == "cycle_pruned")
        return HbtPhysicalFailureReason::CyclePruned;
    if (value == "disconnected_pin_component")
        return HbtPhysicalFailureReason::DisconnectedPinComponent;
    return HbtPhysicalFailureReason::PairIncomplete;
}

static inline bool hbt_selector_failure_is_disconnected_component(
    const char *reason) {
    return reason != nullptr &&
           std::string(reason) == "hbt_endpoint_terminal_classification";
}

static inline bool hbt_selector_failure_is_borrowed_component(
    const char *reason) {
    return reason != nullptr && std::string(reason) == "borrowed_component";
}

}  // namespace graph

// materialized route pair 携带的角色标签。它们只描述表示，不做 routing
// 决策；HBT、attachment 和 borrowed-die detour 在 canonicalization 后仍可
// 被识别，避免 transaction 悄悄留下没有 attachment 的裸 HBT。
namespace graph {

enum class MaterializedRouteRoleCpu : unsigned char {
    Ordinary = 0,
    HbtEdge = 1,
    HbtAttachment = 2,
    HbtBorrowedDetour = 3
};

struct MaterializedRoutePairCpu {
    int p0 = -1;
    int p1 = -1;
    bool hbt_pair = false;
    MaterializedRouteRoleCpu role = MaterializedRouteRoleCpu::Ordinary;
    int hbt_transaction_id = -1;
};

enum class PhysicalHbtServiceStatusCpu : unsigned char {
    NoWork = 0,
    Complete,
    Deadline,
    Fatal,
};

struct PhysicalHbtServiceResultCpu {
    PhysicalHbtServiceStatusCpu status =
        PhysicalHbtServiceStatusCpu::NoWork;
    std::uint64_t work_units = 1;
};

// Result contract for the complete 0-to-2 HBT candidate domain.  The builder
// remains with the routing owner; this value carries only domain status and
// the shared lazy cursor produced by the HBT module.
enum class Stage3CompleteHbtPairCursorBuildErrorCpu : unsigned char {
    None = 0,
    InactiveBackend,
    InvalidInput,
    InvalidAttachmentRegion,
    InvalidReleaseOverlay,
    RoleSiteDomainRejected,
    SharedAuthorityRejected,
    PairCursorAdapterRejected,
};

struct Stage3CompleteHbtPairCursorBuildCpu {
    Stage3CompleteHbtPairCursorBuildErrorCpu error =
        Stage3CompleteHbtPairCursorBuildErrorCpu::InvalidInput;
    f3dgr::metal_sharing::CompleteHbtRoleSiteDomainStats role_domain_stats;
    size_t complete_site_count = 0;
    f3dgr::metal_sharing::CompleteHbtPairCursor cursor;

    bool valid() const {
        const bool complete_role_orders_fit =
            complete_site_count <=
            std::numeric_limits<size_t>::max() / 2;
        return error == Stage3CompleteHbtPairCursorBuildErrorCpu::None &&
               cursor.valid() && cursor.usesSharedSiteAuthority() &&
               cursor.sharedSiteCount() == complete_site_count &&
               cursor.perCursorOwnedSiteIdentityCount() == 0 &&
               complete_role_orders_fit &&
               cursor.perCursorOrderEntryCount() ==
                   2 * complete_site_count;
    }
};

// Immutable HBT transfer anchor shared by topology collection and candidate
// evaluation.  Discovery and ordering remain owned by the routing pipeline.
struct Stage3PairedHbtTransferAnchorCpu {
    int lower = -1;
    int upper = -1;
    int lower_l = -1;
    int upper_l = -1;
    int lower_die = -1;
    int upper_die = -1;
    int xmin = 0;
    int xmax = 0;
    int ymin = 0;
    int ymax = 0;
    // H3D optimal-region candidates are emitted in matched pairs. Legacy seed
    // anchors leave pair_id/role at -1 and may still be combined freely.
    int optimal_pair_id = -1;
    int optimal_region_role = -1;
    double placement_score = INF;
};

}  // namespace graph

#endif  // F3DGR_HBT_BODY_EMITTED
#ifdef F3DGR_HBT_EXTERNAL_INCLUDE
#undef F3DGR_HBT_EXTERNAL_INCLUDE
#endif

#if defined(F3DGR_HBT_GRID_TRANSITION_PART)
// HBT resource usage, layer transitions and assignment checks.
    inline bool isDieCrossingAdjacent(int l1, int l2) {
        if (!three_d_enabled || three_d_layer_to_die == nullptr || l1 == l2) return false;
        if (l1 < 0 || l2 < 0 || l1 >= L || l2 >= L) return false;
        return three_d_layer_to_die[l1] != three_d_layer_to_die[l2];
    }

    inline bool isLegalHBTEdge(int l, int x, int y) {
        if (!three_d_enabled || three_d_hbt_edge_legal == nullptr) return false;
        if (l < 0 || l + 1 >= L) return false;
        if (!isDieCrossingAdjacent(l, l + 1)) return false;
        if (!IDX_in_bounds(l, x, y)) return false;
        int idx = IDX(l, x, y);
        if (three_d_hbt_edge_legal[idx] == 0) return false;
        int ux = (three_d_hbt_edge_upper_x != nullptr) ? three_d_hbt_edge_upper_x[idx] : x;
        int uy = (three_d_hbt_edge_upper_y != nullptr) ? three_d_hbt_edge_upper_y[idx] : y;
        if (ux < 0 || uy < 0) {
            ux = x;
            uy = y;
        }
        return IDX_in_bounds(l + 1, ux, uy);
    }

    inline int getHBTEdgeUpperX(int l, int x, int y) {
        if (!isLegalHBTEdge(l, x, y)) return x;
        int idx = IDX(l, x, y);
        return (three_d_hbt_edge_upper_x != nullptr && three_d_hbt_edge_upper_x[idx] >= 0)
            ? three_d_hbt_edge_upper_x[idx] : x;
    }

    inline int getHBTEdgeUpperY(int l, int x, int y) {
        if (!isLegalHBTEdge(l, x, y)) return y;
        int idx = IDX(l, x, y);
        return (three_d_hbt_edge_upper_y != nullptr && three_d_hbt_edge_upper_y[idx] >= 0)
            ? three_d_hbt_edge_upper_y[idx] : y;
    }

    inline bool isLegalOffsetHBTEdge(
        int lower_l, int lower_x, int lower_y, int upper_x, int upper_y) {
        if (!isLegalHBTEdge(lower_l, lower_x, lower_y)) return false;
        return getHBTEdgeUpperX(lower_l, lower_x, lower_y) == upper_x &&
               getHBTEdgeUpperY(lower_l, lower_x, lower_y) == upper_y;
    }

    inline float getHBTEdgeCapacity(int l, int x, int y) {
        if (!isLegalHBTEdge(l, x, y) || three_d_hbt_edge_capacity == nullptr) return 0.0f;
        return three_d_hbt_edge_capacity[IDX(l, x, y)];
    }

    inline float getHBTEdgeDemand(int l, int x, int y) {
        if (!isLegalHBTEdge(l, x, y) || three_d_hbt_edge_demand == nullptr) return 0.0f;
        return three_d_hbt_edge_demand[IDX(l, x, y)];
    }

    inline float getHBTEdgeEffectiveUsage(
        int l, int x, int y) {
        if (!isLegalHBTEdge(l, x, y)) return 0.0f;
        float planned = three_d_hbt_edge_reserved != nullptr
            ? three_d_hbt_edge_reserved[IDX(l, x, y)] : 0.0f;
        float committed = three_d_hbt_edge_demand != nullptr
            ? three_d_hbt_edge_demand[IDX(l, x, y)] : 0.0f;
        return three_d_hbt_resource_phase ==
                   (int)f3dgr::HbtResourcePhase::Planning
            ? max(0.0f, planned)
            : max(0.0f, committed);
    }

    inline float getHBTEdgeCost(int l, int x, int y, float extra_demand = 0.0f) {
        if (!isLegalHBTEdge(l, x, y)) return INF;
        float cap = getHBTEdgeCapacity(l, x, y);
        // Planning reservations and committed physical demand are consecutive
        // ledger phases.  They must never be added together.
        float dem = getHBTEdgeEffectiveUsage(l, x, y) + extra_demand;
        float base = (three_d_hbt_edge_cost != nullptr) ? three_d_hbt_edge_cost[IDX(l, x, y)] : 1.0f;
        if (cap <= 0.001f) return base + 1.0e6f * max(0.0f, dem);
        float overflow = max(0.0f, dem - cap);
        // A legal HBT use inside the contest's 30% free global budget is an
        // intended metal-sharing resource, not a local utilization penalty.
        // Site feasibility remains a hard capacity check at the replacement
        // layer; this cost only separates base site/access cost from overflow.
        return base * (1.0f + 8.0f * overflow);
    }

inline bool isCrossTier(int l1, int l2) {
    if (!three_d_enabled || three_d_layer_to_tier == nullptr) return false;
    if (l1 < 0 || l2 < 0 || l1 >= L || l2 >= L) return false;
    return three_d_layer_to_tier[l1] != three_d_layer_to_tier[l2];
}

inline bool isHBTPermittedAtLayer(int l) {
    if (!three_d_enabled || three_d_is_hbt_entry_layer == nullptr) return true;
    if (l < 0 || l >= L) return false;
    return !three_d_is_hbt_entry_layer[l];
}

inline bool isAllowedTierTransition(int l1, int l2) {
    if (!three_d_enabled || three_d_layer_to_tier == nullptr || three_d_allowed_tier_transition == nullptr) return true;
    if (l1 < 0 || l2 < 0 || l1 >= L || l2 >= L) return false;
    int t1 = three_d_layer_to_tier[l1], t2 = three_d_layer_to_tier[l2];
    if (t1 < 0 || t2 < 0 || t1 >= three_d_num_tiers || t2 >= three_d_num_tiers) return false;
    return three_d_allowed_tier_transition[t1 * three_d_num_tiers + t2];
}

inline bool isLegalLayerTransition(int l1, int l2) {
    if (!three_d_enabled) return true;
    if (l1 == l2) return true;
    if (!isAllowedTierTransition(l1, l2)) return false;
    if (!isHBTPermittedAtLayer(l2)) return false;
    if (three_d_hbt_total > 0 && isDieCrossingAdjacent(l1, l2)) {
        int used = three_d_hbt_used_count;
        if (used >= three_d_hbt_total) return false;
    }
    return true;
}

inline float getTransitionPenalty(int l1, int l2) {
    if (!three_d_enabled || l1 == l2) return 0.0f;
    if (l1 < 0 || l2 < 0 || l1 >= L || l2 >= L) return 0.0f;
    float p = 0.0f;
    if (three_d_layer_to_tier != nullptr && three_d_transition_penalty != nullptr) {
        int t1 = three_d_layer_to_tier[l1], t2 = three_d_layer_to_tier[l2];
        if (t1 >= 0 && t2 >= 0 && t1 < three_d_num_tiers && t2 < three_d_num_tiers)
            p += three_d_transition_penalty[t1 * three_d_num_tiers + t2];
    }
    if (isDieCrossingAdjacent(l1, l2)) {
        // A die crossing already pays the ordinary via baseline. The HBT
        // scale adds the requested premium without creating a standalone HBT
        // reward or changing the authoritative resource gates.
        const float hbt_scale = static_cast<float>(
            max(0.0, ROUTING_HBT_COST_SCALE));
        p += (hbt_scale - 1.0f) *
             static_cast<float>(db::unit_via_cost);
        p += hbt_scale * three_d_hbt_via_penalty;
        if (!ENABLE_AGGRESSIVE_HBT_LAYER_ASSIGNMENT) p += HBT_BACKBONE_EXTRA_PENALTY;
    }
    return p;
}

inline bool isLegalLayerInterval(int minl, int maxl) {
    if (!three_d_enabled) return true;
    if (minl > maxl) return false;
    for (int l = minl; l < maxl; l++) {
        if (!isLegalLayerTransition(l, l + 1)) return false;
    }
    return true;
}

// ===================== Unified 3D legality wrappers (mainline 3.1) =====================
// Layer index semantics for all wrappers below: l/l1/l2 are internal route layers (route_l in [0, L)).
// These wrappers are the single entry points for transition/interval/HBT utility queries.
// They DO NOT introduce new rules; they delegate to existing legality logic in this file.
inline bool isLegalLayerForNet(int l, int net_id = -1) {
    (void)net_id; // current codebase has no per-net layer availability table yet.
    return l >= 0 && l < L;
}

inline bool isLegalTransition(int l1, int l2) {
    return isLegalLayerTransition(l1, l2);
}

inline bool isLegalLayerIntervalUnified(int minl, int maxl) {
    return isLegalLayerInterval(minl, maxl);
}

// HBT cost model helper:
// - returns die-crossing step count over [min(l1,l2), max(l1,l2)) transitions.
// - does not apply budget; use canAffordHBT() for budget check.
inline int hbtCostIfTraverseDie(int l1, int l2) {
    if (l1 == l2) return 0;
    int minl = min(l1, l2), maxl = max(l1, l2);
    int cost = 0;
    for (int l = minl; l < maxl; ++l) {
        if (isDieCrossingAdjacent(l, l + 1)) cost++;
    }
    return cost;
}

inline bool canAffordHBT(int current_used, int extra_cost) {
    if (three_d_hbt_total <= 0) return true;
    return current_used + extra_cost <= three_d_hbt_total;
}

inline bool pairedHBTAssignmentMatchesNet(
    int net_id,
    int lower_l,
    int lower_x,
    int lower_y,
    int upper_x,
    int upper_y) {
    if (!three_d_paired_hbt_assignment_enabled) return true;
    if (!three_d_enabled || !isDieCrossingAdjacent(lower_l, lower_l + 1)) return true;
    if (three_d_backend_hbt_reselection_active)
        return isLegalOffsetHBTEdge(lower_l, lower_x, lower_y, upper_x, upper_y);
    if (net_id < 0 || net_id >= NET_NUM ||
        three_d_net_paired_hbt_start == nullptr ||
        three_d_net_paired_hbt_count == nullptr)
        return false;
    int start = three_d_net_paired_hbt_start[net_id];
    int count = three_d_net_paired_hbt_count[net_id];
    if (count <= 0) return false;
    for (int i = 0; i < count; ++i) {
        int idx = start + i;
        if (idx < 0 || idx >= three_d_paired_hbt_assignment_total) continue;
        if (three_d_paired_hbt_lower_l[idx] == lower_l &&
            three_d_paired_hbt_lower_x[idx] == lower_x &&
            three_d_paired_hbt_lower_y[idx] == lower_y &&
            three_d_paired_hbt_upper_x[idx] == upper_x &&
            three_d_paired_hbt_upper_y[idx] == upper_y)
            return true;
    }
    return false;
}

inline bool pairedHBTSameCoordIntervalPermittedForNet(
    int net_id,
    int minl,
    int maxl,
    int x,
    int y);

inline bool pairedHBTTransitionPermittedForNet(
    int net_id,
    int l0,
    int x0,
    int y0,
    int l1,
    int x1,
    int y1) {
    if (!three_d_paired_hbt_assignment_enabled) return true;
    if (l0 == l1) return true;
    int lo = min(l0, l1), hi = max(l0, l1);
    if (hi != lo + 1) {
        if (x0 != x1 || y0 != y1) return false;
        return pairedHBTSameCoordIntervalPermittedForNet(net_id, lo, hi, x0, y0);
    }
    if (!isDieCrossingAdjacent(lo, lo + 1)) return true;
    int lower_x = (l0 == lo) ? x0 : x1;
    int lower_y = (l0 == lo) ? y0 : y1;
    int upper_x = (l0 == lo) ? x1 : x0;
    int upper_y = (l0 == lo) ? y1 : y0;
    if (!isLegalOffsetHBTEdge(lo, lower_x, lower_y, upper_x, upper_y)) return false;
    return pairedHBTAssignmentMatchesNet(net_id, lo, lower_x, lower_y, upper_x, upper_y);
}

inline bool pairedHBTSameCoordIntervalPermittedForNet(
    int net_id,
    int minl,
    int maxl,
    int x,
    int y) {
    if (!three_d_paired_hbt_assignment_enabled) return true;
    for (int l = minl; l < maxl; ++l) {
        if (!isDieCrossingAdjacent(l, l + 1)) continue;
        if (!isLegalOffsetHBTEdge(l, x, y, x, y)) return false;
        if (three_d_backend_hbt_reselection_active) continue;
        if (!pairedHBTAssignmentMatchesNet(net_id, l, x, y, x, y)) return false;
    }
    return true;
}

#endif  // F3DGR_HBT_GRID_TRANSITION_PART

#if defined(F3DGR_HBT_ASSIGNMENT_SCOPE_OBSERVATION_PART)
// Paired-HBT scope traversal and crossing observation.
static inline int paired_hbt_scope_net_id_cpu(int net_id) {
    if (net_id >= 0 && net_id < (int)nets.size()) {
        int db_net_id = nets[net_id].original_net_id;
        if (db_net_id >= 0) return db_net_id;
    }
    return net_id;
}

template <typename Fn>
static inline void for_each_paired_hbt_scope_edge_cpu(int net_id, Fn &&fn) {
    if (net_id < 0 || net_id >= (int)nets.size()) return;
    auto emit_net = [&] (int scoped_net_id) {
        if (scoped_net_id < 0 || scoped_net_id >= (int)nets.size()) return;
        for (const auto &cand : nets[scoped_net_id].selected_hbt_edges)
            fn(scoped_net_id, cand);
    };
    emit_net(net_id);
    int db_net_id = nets[net_id].original_net_id;
    if (db_net_id < 0 || db_net_id >= (int)db::nets.size()) return;
    for (int scoped_net_id : db::nets[db_net_id].subnets) {
        if (scoped_net_id == net_id) continue;
        emit_net(scoped_net_id);
    }
}

static inline string hbt_assignment_key_string(
    int net_id,
    int lower_l,
    int lower_x,
    int lower_y,
    int upper_l,
    int upper_x,
    int upper_y) {
    return to_string(net_id) + ":" + to_string(lower_l) + "," +
           to_string(lower_x) + "," + to_string(lower_y) + "," +
           to_string(upper_l) + "," + to_string(upper_x) + "," +
           to_string(upper_y);
}

static inline void observe_paired_hbt_crossings_for_route_pair_cpu(
    int net_id,
    int p0,
    int p1,
    unordered_set<string> &observed_keys) {
    if (p0 < 0 || p1 < 0 || p0 >= TOTAL_GRID_SIZE || p1 >= TOTAL_GRID_SIZE)
        return;
    GridCoord c0 = IDX_decode(p0);
    GridCoord c1 = IDX_decode(p1);
    if (c0.l == c1.l) return;
    int lo = min(c0.l, c1.l);
    int hi = max(c0.l, c1.l);
    if (hi == lo + 1 && isDieCrossingAdjacent(lo, hi)) {
        int lower_x = (c0.l == lo) ? c0.x : c1.x;
        int lower_y = (c0.l == lo) ? c0.y : c1.y;
        int upper_x = (c0.l == lo) ? c1.x : c0.x;
        int upper_y = (c0.l == lo) ? c1.y : c0.y;
        if (!isLegalOffsetHBTEdge(lo, lower_x, lower_y, upper_x, upper_y))
            return;
        observed_keys.insert(hbt_assignment_key_string(
            paired_hbt_scope_net_id_cpu(net_id),
            lo, lower_x, lower_y, hi, upper_x, upper_y));
        return;
    }
    if (c0.x != c1.x || c0.y != c1.y) return;
    if (!isLegalLayerIntervalUnified(lo, hi)) return;
    for (int l = lo; l < hi; ++l) {
        if (!isDieCrossingAdjacent(l, l + 1)) continue;
        int upper_x = getHBTEdgeUpperX(l, c0.x, c0.y);
        int upper_y = getHBTEdgeUpperY(l, c0.x, c0.y);
        if (!isLegalOffsetHBTEdge(l, c0.x, c0.y, upper_x, upper_y))
            continue;
        observed_keys.insert(hbt_assignment_key_string(
            paired_hbt_scope_net_id_cpu(net_id),
            l, c0.x, c0.y, l + 1, upper_x, upper_y));
    }
}

#endif  // F3DGR_HBT_ASSIGNMENT_SCOPE_OBSERVATION_PART

#if defined(F3DGR_HBT_STAGE3_PAIR_SCOPE_PART)
// Stage3 paired-HBT role-site cursor, anchors and expanded scope.
static inline bool stage3_layer_mask_allows_layer_cpu(
    const vector<unsigned char> &layer_mask,
    int l) {
    if (l < 0 || l >= L) return false;
    if (layer_mask.empty()) return true;
    return l < (int)layer_mask.size() && layer_mask[l] != 0;
}

static inline vector<unsigned char> stage3_paired_hbt_expanded_layer_mask_cpu(
    int net_id,
    const Stage3DieLocalSubnetCpu &subnet) {
    vector<unsigned char> mask = subnet.layer_allowed;
    if ((int)mask.size() < L) mask.resize(max(0, L), 0);
    for (int l : subnet.layers)
        if (l >= 0 && l < L) mask[l] = 1;

    if (!three_d_enabled || three_d_layer_to_die == nullptr ||
        !ENABLE_3D_PAIRED_HBT_ASSIGNMENT ||
        !ENABLE_AGGRESSIVE_HBT_LAYER_ASSIGNMENT ||
        net_id < 0 || net_id >= (int)nets.size())
        return mask;
    if (three_d_backend_hbt_reselection_active) {
        fill(mask.begin(), mask.end(), 1);
        return mask;
    }
    auto mark_die_layers = [&] (int die) {
        if (die < 0) return;
        for (int l = 0; l < L; ++l)
            if (stage3_layer_die_cpu(l) == die)
                mask[l] = 1;
    };

    mark_die_layers(subnet.die);
    for_each_paired_hbt_scope_edge_cpu(net_id, [&] (
        int,
        net::HBTEdgeCandidate cand) {
        if (!normalize_hbt_candidate_cpu(cand)) return;
        mark_die_layers(stage3_layer_die_cpu(cand.lower_l));
        mark_die_layers(stage3_layer_die_cpu(cand.upper_l));
    });
    return mask;
}

// Complete role-site/cursor builder for the new fair 0-to-2 flow.  Keep this
// separate from stage3_collect_optimal_region_hbt_pair_anchors_cpu(): the
// latter is the legacy bounded API and materializes a selected pair prefix.
// Here the immutable legal table and per-use capacity define membership.
// Current demand plus the signed release overlay is retained only for
// post-peek revalidation/ordering; it must not delete an identity.  H3D
// region/resource quantities likewise define stable role ordering only.
static inline Stage3CompleteHbtPairCursorBuildCpu
stage3_build_complete_optimal_region_hbt_pair_cursor_cpu(
    const vector<int> &first_terminals,
    const vector<int> &second_terminals,
    int route_die,
    int borrowed_die,
    const vector<float> &hbt_demand_cpu,
    const f3dgr::ManhattanOptimalRegion *first_region_override = nullptr,
    const f3dgr::ManhattanOptimalRegion *second_region_override = nullptr,
    const vector<pair<int, double>> *hbt_release_overlay = nullptr,
    double demand_factor = 1.0,
    bool require_backend_reselection_owner = true) {
    Stage3CompleteHbtPairCursorBuildCpu result;
    if ((require_backend_reselection_owner &&
         !three_d_backend_hbt_reselection_active) ||
        !ENABLE_CONTEST_METAL_SHARING_CONTRACT || !three_d_enabled ||
        three_d_layer_to_die == nullptr ||
        three_d_hbt_edge_legal == nullptr ||
        three_d_hbt_edge_capacity == nullptr ||
        hbt_demand_cpu.size() < static_cast<size_t>(TOTAL_GRID_SIZE)) {
        result.error =
            Stage3CompleteHbtPairCursorBuildErrorCpu::InactiveBackend;
        return result;
    }
    if (route_die < 0 || borrowed_die < 0 ||
        route_die == borrowed_die || !std::isfinite(demand_factor) ||
        demand_factor <= 0.0) {
        result.error =
            Stage3CompleteHbtPairCursorBuildErrorCpu::InvalidInput;
        return result;
    }

    auto terminal_points = [] (const vector<int> &nodes) {
        vector<f3dgr::PlanarPoint> points;
        points.reserve(nodes.size());
        for (int node : nodes) {
            if (node < 0 || node >= TOTAL_GRID_SIZE) continue;
            GridCoord gc = IDX_decode(node);
            if (!IDX_in_bounds(gc.l, gc.x, gc.y)) continue;
            points.push_back({gc.x, gc.y});
        }
        sort(points.begin(), points.end(), [] (const auto &lhs,
                                                const auto &rhs) {
            return tie(lhs.x, lhs.y) < tie(rhs.x, rhs.y);
        });
        points.erase(unique(points.begin(), points.end(), [] (
            const auto &lhs, const auto &rhs) {
                return lhs.x == rhs.x && lhs.y == rhs.y;
            }), points.end());
        return points;
    };
    const vector<f3dgr::PlanarPoint> first_points =
        terminal_points(first_terminals);
    const vector<f3dgr::PlanarPoint> second_points =
        terminal_points(second_terminals);
    const f3dgr::ManhattanOptimalRegion first_region =
        first_region_override != nullptr && first_region_override->valid
            ? *first_region_override
            : f3dgr::manhattanOptimalRegion(first_points);
    const f3dgr::ManhattanOptimalRegion second_region =
        second_region_override != nullptr && second_region_override->valid
            ? *second_region_override
            : f3dgr::manhattanOptimalRegion(second_points);
    if (!first_region.valid || !second_region.valid) {
        result.error = Stage3CompleteHbtPairCursorBuildErrorCpu::
            InvalidAttachmentRegion;
        return result;
    }

    unordered_map<int, double> releasable_hbt_demand;
    if (hbt_release_overlay != nullptr) {
        releasable_hbt_demand.reserve(hbt_release_overlay->size());
        for (const auto &delta : *hbt_release_overlay) {
            if (delta.first < 0 || delta.first >= TOTAL_GRID_SIZE ||
                !std::isfinite(delta.second) ||
                !three_d_hbt_edge_legal[delta.first]) {
                result.error = Stage3CompleteHbtPairCursorBuildErrorCpu::
                    InvalidReleaseOverlay;
                return result;
            }
            double &release = releasable_hbt_demand[delta.first];
            const double next = release - delta.second;
            if (!std::isfinite(next)) {
                result.error = Stage3CompleteHbtPairCursorBuildErrorCpu::
                    InvalidReleaseOverlay;
                return result;
            }
            release = next;
        }
        for (auto &entry : releasable_hbt_demand)
            entry.second = max(0.0, entry.second);
    }

    // Cache legal-table indices for one site-topology revision. Demand, release, capacity,
    // and resource price are sampled afresh for this revision.
    static const unsigned char *cached_legal_ptr = nullptr;
    static int cached_total_grid_size = -1;
    static std::uint64_t cached_site_revision = std::numeric_limits<std::uint64_t>::max();
    static vector<int> legal_hbt_indices;
    if (cached_legal_ptr != three_d_hbt_edge_legal ||
        cached_total_grid_size != TOTAL_GRID_SIZE ||
        cached_site_revision != f3dgr::hbt_site_topology_revision) {
        legal_hbt_indices.clear();
        legal_hbt_indices.reserve(max(0, three_d_hbt_edge_legal_count));
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx)
            if (three_d_hbt_edge_legal[idx])
                legal_hbt_indices.push_back(idx);
        cached_legal_ptr = three_d_hbt_edge_legal;
        cached_total_grid_size = TOTAL_GRID_SIZE;
        cached_site_revision = f3dgr::hbt_site_topology_revision;
    }

    vector<f3dgr::OptimalRegionHbtSite> sites;
    sites.reserve(legal_hbt_indices.size());
    for (int idx : legal_hbt_indices) {
        GridCoord lower = IDX_decode(idx);
        if (!isLegalHBTEdge(lower.l, lower.x, lower.y)) continue;
        const int upper_x =
            getHBTEdgeUpperX(lower.l, lower.x, lower.y);
        const int upper_y =
            getHBTEdgeUpperY(lower.l, lower.x, lower.y);
        if (!IDX_in_bounds(lower.l + 1, upper_x, upper_y)) continue;
        const int lower_die = stage3_layer_die_cpu(lower.l);
        const int upper_die = stage3_layer_die_cpu(lower.l + 1);
        const bool requested_interface =
            (lower_die == route_die && upper_die == borrowed_die) ||
            (upper_die == route_die && lower_die == borrowed_die);
        if (!requested_interface) continue;

        const double capacity = static_cast<double>(
            getHBTEdgeCapacity(lower.l, lower.x, lower.y));
        const double demand = static_cast<double>(hbt_demand_cpu[idx]);
        const double resource_price = static_cast<double>(getHBTEdgeCost(
            lower.l, lower.x, lower.y,
            static_cast<float>(demand_factor)));
        double releasable = 0.0;
        const auto release = releasable_hbt_demand.find(idx);
        if (release != releasable_hbt_demand.end() &&
            std::isfinite(demand))
            releasable = min(max(0.0, demand),
                             max(0.0, release->second));
        sites.push_back(
            {idx,
             IDX(lower.l, lower.x, lower.y),
             IDX(lower.l + 1, upper_x, upper_y),
             lower_die, upper_die,
             {lower.x, lower.y}, {upper_x, upper_y},
             capacity, demand, resource_price, releasable});
    }

    f3dgr::metal_sharing::CompleteHbtRoleSiteDomain role_domain =
        f3dgr::metal_sharing::buildCompleteHbtRoleSiteDomain(
            first_region, second_region, route_die, borrowed_die,
            sites, demand_factor);
    if (!role_domain.valid()) {
        result.error = Stage3CompleteHbtPairCursorBuildErrorCpu::
            RoleSiteDomainRejected;
        return result;
    }
    result.role_domain_stats = role_domain.stats;
    result.complete_site_count = role_domain.entry_sites.size();

    auto decoded_point = [] (int node)
        -> std::optional<f3dgr::metal_sharing::PlacedGridPoint> {
        if (node < 0 || node >= TOTAL_GRID_SIZE)
            return std::nullopt;
        const GridCoord gc = IDX_decode(node);
        if (!IDX_in_bounds(gc.l, gc.x, gc.y)) return std::nullopt;
        const int die = stage3_layer_die_cpu(gc.l);
        if (die < 0) return std::nullopt;
        return f3dgr::metal_sharing::PlacedGridPoint{
            die, gc.l, gc.x, gc.y};
    };
    using SharedAuthority =
        f3dgr::metal_sharing::CompleteHbtSharedSiteAuthority;
    static const unsigned char *authority_legal_ptr = nullptr;
    static const float *authority_capacity_ptr = nullptr;
    static int authority_total_grid_size = -1;
    static std::uint64_t authority_site_revision = std::numeric_limits<std::uint64_t>::max();
    static map<tuple<int, int, double>,
               shared_ptr<const SharedAuthority>> shared_authorities;
    if (authority_legal_ptr != three_d_hbt_edge_legal ||
        authority_capacity_ptr != three_d_hbt_edge_capacity ||
        authority_total_grid_size != TOTAL_GRID_SIZE ||
        authority_site_revision != f3dgr::hbt_site_topology_revision) {
        shared_authorities.clear();
        authority_legal_ptr = three_d_hbt_edge_legal;
        authority_capacity_ptr = three_d_hbt_edge_capacity;
        authority_total_grid_size = TOTAL_GRID_SIZE;
        authority_site_revision = f3dgr::hbt_site_topology_revision;
    }
    const tuple<int, int, double> authority_key{
        route_die, borrowed_die, demand_factor};
    shared_ptr<const SharedAuthority> shared_authority;
    const auto cached_authority = shared_authorities.find(authority_key);
    if (cached_authority != shared_authorities.end()) {
        shared_authority = cached_authority->second;
    } else {
        auto built_authority =
            f3dgr::metal_sharing::buildCompleteHbtSharedSiteAuthority(
                role_domain, decoded_point);
        if (!built_authority.valid()) {
            result.error = Stage3CompleteHbtPairCursorBuildErrorCpu::
                SharedAuthorityRejected;
            return result;
        }
        shared_authority = std::move(built_authority.authority);
        shared_authorities.emplace(authority_key, shared_authority);
    }
    auto adapted =
        f3dgr::metal_sharing::
            adaptCompleteHbtRoleSiteDomainToSharedPairCursor(
                role_domain, decoded_point, std::move(shared_authority));
    if (!adapted.valid()) {
        result.error = Stage3CompleteHbtPairCursorBuildErrorCpu::
            PairCursorAdapterRejected;
        return result;
    }
    result.cursor = std::move(adapted.cursor);
    result.error = Stage3CompleteHbtPairCursorBuildErrorCpu::None;
    return result;
}

// Convert exactly one leased directed identity into the legacy path builder's
// two-anchor ABI.  This is an adapter, not pair enumeration: the vector always
// contains role 0 followed by role 1 for one pair_id and can never hide a
// prefix/suffix.  Re-read the immutable HBT table so a corrupted or stale
// cursor identity fails closed before path construction.
static inline bool stage3_complete_hbt_pair_to_bound_anchors_cpu(
    const f3dgr::metal_sharing::DirectedHbtPairIdentity &pair_identity,
    int route_die,
    int borrowed_die,
    vector<Stage3PairedHbtTransferAnchorCpu> &anchors) {
    anchors.clear();
    if (route_die < 0 || borrowed_die < 0 || route_die == borrowed_die ||
        three_d_hbt_edge_legal == nullptr)
        return false;

    auto make_anchor = [&] (
        const f3dgr::metal_sharing::HbtSite &site,
        int role,
        Stage3PairedHbtTransferAnchorCpu &anchor) {
        if (!site.legal || site.stable_site_id == 0 ||
            site.stable_site_id >
                static_cast<std::uint64_t>(TOTAL_GRID_SIZE) ||
            site.route_endpoint.die != route_die ||
            site.borrowed_endpoint.die != borrowed_die)
            return false;
        const int site_idx = static_cast<int>(site.stable_site_id - 1);
        if (site_idx < 0 || site_idx >= TOTAL_GRID_SIZE ||
            !three_d_hbt_edge_legal[site_idx])
            return false;
        const GridCoord lower = IDX_decode(site_idx);
        if (!IDX_in_bounds(lower.l, lower.x, lower.y) ||
            !isLegalHBTEdge(lower.l, lower.x, lower.y))
            return false;
        const int upper_x =
            getHBTEdgeUpperX(lower.l, lower.x, lower.y);
        const int upper_y =
            getHBTEdgeUpperY(lower.l, lower.x, lower.y);
        if (!IDX_in_bounds(lower.l + 1, upper_x, upper_y)) return false;
        const int lower_node = IDX(lower.l, lower.x, lower.y);
        const int upper_node = IDX(lower.l + 1, upper_x, upper_y);
        const int lower_die = stage3_layer_die_cpu(lower.l);
        const int upper_die = stage3_layer_die_cpu(lower.l + 1);
        const int expected_route_node = lower_die == route_die
            ? lower_node : (upper_die == route_die ? upper_node : -1);
        const int expected_borrowed_node = lower_die == borrowed_die
            ? lower_node : (upper_die == borrowed_die ? upper_node : -1);
        if (expected_route_node < 0 || expected_borrowed_node < 0 ||
            !IDX_in_bounds(site.route_endpoint.layer,
                           site.route_endpoint.x,
                           site.route_endpoint.y) ||
            !IDX_in_bounds(site.borrowed_endpoint.layer,
                           site.borrowed_endpoint.x,
                           site.borrowed_endpoint.y) ||
            IDX(site.route_endpoint.layer,
                site.route_endpoint.x,
                site.route_endpoint.y) != expected_route_node ||
            IDX(site.borrowed_endpoint.layer,
                site.borrowed_endpoint.x,
                site.borrowed_endpoint.y) != expected_borrowed_node)
            return false;

        anchor.lower = lower_node;
        anchor.upper = upper_node;
        anchor.lower_l = lower.l;
        anchor.upper_l = lower.l + 1;
        anchor.lower_die = lower_die;
        anchor.upper_die = upper_die;
        anchor.xmin = min(lower.x, upper_x);
        anchor.xmax = max(lower.x, upper_x);
        anchor.ymin = min(lower.y, upper_y);
        anchor.ymax = max(lower.y, upper_y);
        anchor.optimal_pair_id = 0;
        anchor.optimal_region_role = role;
        anchor.placement_score = 0.0;
        return true;
    };

    Stage3PairedHbtTransferAnchorCpu entry;
    Stage3PairedHbtTransferAnchorCpu exit;
    if (!make_anchor(pair_identity.entry_site, 0, entry) ||
        !make_anchor(pair_identity.exit_site, 1, exit) ||
        entry.lower == exit.lower || entry.upper == exit.upper)
        return false;
    anchors.push_back(entry);
    anchors.push_back(exit);
    return true;
}

static inline int stage3_collect_optimal_region_hbt_pair_anchors_cpu(
    const vector<int> &first_terminals,
    const vector<int> &second_terminals,
    int route_die,
    const vector<float> &hbt_demand_cpu,
    int max_pairs,
    int max_fine_span,
    int &xmin,
    int &xmax,
    int &ymin,
    int &ymax,
    vector<Stage3PairedHbtTransferAnchorCpu> &out,
    const f3dgr::ManhattanOptimalRegion *first_region_override = nullptr,
    const f3dgr::ManhattanOptimalRegion *second_region_override = nullptr,
    const vector<pair<int, double>> *hbt_release_overlay = nullptr,
    double demand_factor = 1.0,
    bool require_backend_reselection_owner = true) {
    // Physical/Maze callers require backend ownership.  Initial Route passes
    // false only while it owns the serial Planning-phase reservation ledger;
    // the legal-site generator is shared, but exact whole-net acceptance and
    // atomic publication remain stage-specific.
    out.clear();
    if ((require_backend_reselection_owner &&
         !three_d_backend_hbt_reselection_active) ||
        !ENABLE_CONTEST_METAL_SHARING_CONTRACT ||
        !three_d_enabled || three_d_layer_to_die == nullptr ||
        three_d_hbt_edge_legal == nullptr ||
        three_d_hbt_edge_capacity == nullptr ||
        route_die < 0 || max_pairs <= 0 || max_fine_span <= 0 ||
        !std::isfinite(demand_factor) || demand_factor <= 0.0)
        return 0;

    auto terminal_points = [] (const vector<int> &nodes) {
        vector<f3dgr::PlanarPoint> points;
        points.reserve(nodes.size());
        for (int node : nodes) {
            if (node < 0 || node >= TOTAL_GRID_SIZE) continue;
            GridCoord gc = IDX_decode(node);
            if (!IDX_in_bounds(gc.l, gc.x, gc.y)) continue;
            points.push_back({gc.x, gc.y});
        }
        sort(points.begin(), points.end(), [] (const auto &a, const auto &b) {
            if (a.x != b.x) return a.x < b.x;
            return a.y < b.y;
        });
        points.erase(unique(points.begin(), points.end(), [] (
            const auto &a, const auto &b) {
                return a.x == b.x && a.y == b.y;
            }), points.end());
        return points;
    };
    vector<f3dgr::PlanarPoint> first_points =
        terminal_points(first_terminals);
    vector<f3dgr::PlanarPoint> second_points =
        terminal_points(second_terminals);
    f3dgr::ManhattanOptimalRegion first_region =
        first_region_override != nullptr && first_region_override->valid
            ? *first_region_override
            : f3dgr::manhattanOptimalRegion(first_points);
    f3dgr::ManhattanOptimalRegion second_region =
        second_region_override != nullptr && second_region_override->valid
            ? *second_region_override
            : f3dgr::manhattanOptimalRegion(second_points);
    if (!first_region.valid || !second_region.valid) return 0;

    // A pair move evaluates remove-old + add-new atomically.  Make demand that
    // belongs to the old pair available to the same candidate, otherwise a
    // capacity-1 site occupied by this net would be incorrectly filtered out
    // before the replacement delta has a chance to cancel it.
    unordered_map<int, double> releasable_hbt_demand;
    if (hbt_release_overlay != nullptr) {
        releasable_hbt_demand.reserve(hbt_release_overlay->size() * 2 + 1);
        for (const auto &delta : *hbt_release_overlay) {
            if (delta.first < 0 || delta.first >= TOTAL_GRID_SIZE ||
                !std::isfinite(delta.second))
                continue;
            releasable_hbt_demand[delta.first] += -delta.second;
        }
        for (auto &entry : releasable_hbt_demand)
            entry.second = max(0.0, entry.second);
    }

    // Relocation changes the legal-site table at serial phase boundaries.
    // Cache its revision; demand and price remain live per candidate round.
    static const unsigned char *cached_legal_ptr = nullptr;
    static int cached_total_grid_size = -1;
    static std::uint64_t cached_site_revision = std::numeric_limits<std::uint64_t>::max();
    static vector<int> legal_hbt_indices;
    if (cached_legal_ptr != three_d_hbt_edge_legal ||
        cached_total_grid_size != TOTAL_GRID_SIZE ||
        cached_site_revision != f3dgr::hbt_site_topology_revision) {
        legal_hbt_indices.clear();
        legal_hbt_indices.reserve(max(0, three_d_hbt_edge_legal_count));
        for (int idx = 0; idx < TOTAL_GRID_SIZE; ++idx)
            if (three_d_hbt_edge_legal[idx]) legal_hbt_indices.push_back(idx);
        cached_legal_ptr = three_d_hbt_edge_legal;
        cached_total_grid_size = TOTAL_GRID_SIZE;
        cached_site_revision = f3dgr::hbt_site_topology_revision;
    }

    vector<f3dgr::OptimalRegionHbtSite> sites;
    sites.reserve(legal_hbt_indices.size());
    for (int idx : legal_hbt_indices) {
        GridCoord lower = IDX_decode(idx);
        if (!isLegalHBTEdge(lower.l, lower.x, lower.y)) continue;
        int upper_x = getHBTEdgeUpperX(lower.l, lower.x, lower.y);
        int upper_y = getHBTEdgeUpperY(lower.l, lower.x, lower.y);
        if (!IDX_in_bounds(lower.l + 1, upper_x, upper_y)) continue;
        int lower_die = stage3_layer_die_cpu(lower.l);
        int upper_die = stage3_layer_die_cpu(lower.l + 1);
        if (lower_die != route_die && upper_die != route_die) continue;
        double capacity = max(
            0.0, (double)getHBTEdgeCapacity(lower.l, lower.x, lower.y));
        double demand = idx < (int)hbt_demand_cpu.size()
            ? max(0.0, (double)hbt_demand_cpu[idx])
            : max(0.0, (double)getHBTEdgeDemand(
                           lower.l, lower.x, lower.y));
        double price = (double)getHBTEdgeCost(
            lower.l, lower.x, lower.y, (float)demand_factor);
        double releasable = 0.0;
        auto release_it = releasable_hbt_demand.find(idx);
        if (release_it != releasable_hbt_demand.end())
            releasable = min(demand, max(0.0, release_it->second));
        sites.push_back(
            {idx,
             IDX(lower.l, lower.x, lower.y),
             IDX(lower.l + 1, upper_x, upper_y),
             lower_die, upper_die,
             {lower.x, lower.y}, {upper_x, upper_y},
             capacity, demand, price, releasable});
    }

    f3dgr::OptimalRegionHbtPolicy policy;
    policy.max_pairs = max_pairs;
    policy.borrowed_wire_weight = 1.0;
    policy.endpoint_attachment_weight = 1.0;
    policy.resource_price_weight = 0.01;
    vector<f3dgr::OptimalRegionHbtPair> pairs =
        f3dgr::selectOptimalRegionHbtPairs(
            first_region, second_region, route_die, sites,
            demand_factor, policy);
    if (pairs.empty()) return 0;

    int req_xmin = xmin;
    int req_xmax = xmax;
    int req_ymin = ymin;
    int req_ymax = ymax;
    auto include_node = [&] (int node) {
        GridCoord gc = IDX_decode(node);
        req_xmin = min(req_xmin, gc.x);
        req_xmax = max(req_xmax, gc.x);
        req_ymin = min(req_ymin, gc.y);
        req_ymax = max(req_ymax, gc.y);
    };
    int pair_id = 0;
    for (const auto &pair : pairs) {
        int trial_xmin = req_xmin;
        int trial_xmax = req_xmax;
        int trial_ymin = req_ymin;
        int trial_ymax = req_ymax;
        for (int node : {pair.first_node_on_route_die,
                         pair.first_node_on_borrowed_die,
                         pair.second_node_on_route_die,
                         pair.second_node_on_borrowed_die}) {
            GridCoord gc = IDX_decode(node);
            trial_xmin = min(trial_xmin, gc.x);
            trial_xmax = max(trial_xmax, gc.x);
            trial_ymin = min(trial_ymin, gc.y);
            trial_ymax = max(trial_ymax, gc.y);
        }
        if (trial_xmax - trial_xmin + 1 > max_fine_span ||
            trial_ymax - trial_ymin + 1 > max_fine_span)
            continue;
        auto make_anchor = [&] (
            int route_node, int borrowed_node, int role) {
            GridCoord route_gc = IDX_decode(route_node);
            GridCoord borrowed_gc = IDX_decode(borrowed_node);
            Stage3PairedHbtTransferAnchorCpu anchor;
            bool route_is_lower = route_gc.l < borrowed_gc.l;
            anchor.lower = route_is_lower ? route_node : borrowed_node;
            anchor.upper = route_is_lower ? borrowed_node : route_node;
            GridCoord lower_gc = IDX_decode(anchor.lower);
            GridCoord upper_gc = IDX_decode(anchor.upper);
            anchor.lower_l = lower_gc.l;
            anchor.upper_l = upper_gc.l;
            anchor.lower_die = stage3_layer_die_cpu(lower_gc.l);
            anchor.upper_die = stage3_layer_die_cpu(upper_gc.l);
            anchor.xmin = min(lower_gc.x, upper_gc.x);
            anchor.xmax = max(lower_gc.x, upper_gc.x);
            anchor.ymin = min(lower_gc.y, upper_gc.y);
            anchor.ymax = max(lower_gc.y, upper_gc.y);
            anchor.optimal_pair_id = pair_id;
            anchor.optimal_region_role = role;
            anchor.placement_score = pair.score;
            return anchor;
        };
        out.push_back(make_anchor(pair.first_node_on_route_die,
                                  pair.first_node_on_borrowed_die, 0));
        out.push_back(make_anchor(pair.second_node_on_route_die,
                                  pair.second_node_on_borrowed_die, 1));
        include_node(pair.first_node_on_route_die);
        include_node(pair.first_node_on_borrowed_die);
        include_node(pair.second_node_on_route_die);
        include_node(pair.second_node_on_borrowed_die);
        pair_id++;
    }
    if (out.empty()) return 0;
    xmin = max(0, req_xmin);
    xmax = min(MAX_X - 1, req_xmax);
    ymin = max(0, req_ymin);
    ymax = min(MAX_Y - 1, req_ymax);
    return (int)out.size() / 2;
}


static inline int stage3_transfer_anchor_node_for_die_cpu(
    const Stage3PairedHbtTransferAnchorCpu &anchor,
    int die) {
    if (anchor.lower_die == die) return anchor.lower;
    if (anchor.upper_die == die) return anchor.upper;
    return -1;
}

static inline int stage3_transfer_anchor_other_node_for_die_cpu(
    const Stage3PairedHbtTransferAnchorCpu &anchor,
    int die) {
    if (anchor.lower_die == die) return anchor.upper;
    if (anchor.upper_die == die) return anchor.lower;
    return -1;
}



static inline bool stage3_node_in_paired_hbt_expanded_scope_cpu(
    int enc,
    const vector<unsigned char> &layer_mask) {
    if (enc < 0 || enc >= TOTAL_GRID_SIZE) return false;
    GridCoord gc = IDX_decode(enc);
    return IDX_in_bounds(gc.l, gc.x, gc.y) &&
           stage3_layer_mask_allows_layer_cpu(layer_mask, gc.l);
}

static inline bool stage3_route_pair_in_paired_hbt_expanded_scope_cpu(
    int net_id,
    int a,
    int b,
    const vector<unsigned char> &layer_mask) {
    if (!stage3_node_in_paired_hbt_expanded_scope_cpu(a, layer_mask) ||
        !stage3_node_in_paired_hbt_expanded_scope_cpu(b, layer_mask) ||
        !route_pair_geometry_legal_cpu(a, b))
        return false;
    vector<pair<int, int>> one_pair;
    one_pair.push_back({a, b});
    return route_pairs_respect_paired_hbt_assignment_cpu(net_id, one_pair);
}

static inline bool stage3_path_in_paired_hbt_expanded_scope_cpu(
    int net_id,
    const vector<int> &path,
    const vector<unsigned char> &layer_mask) {
    if (path.empty()) return false;
    for (int enc : path)
        if (!stage3_node_in_paired_hbt_expanded_scope_cpu(enc, layer_mask))
            return false;
    for (int i = 0; i + 1 < (int)path.size(); ++i) {
        if (path[i] == path[i + 1]) continue;
        if (!stage3_route_pair_in_paired_hbt_expanded_scope_cpu(
                net_id, path[i], path[i + 1], layer_mask))
            return false;
    }
    return true;
}

static inline bool stage3_route_pairs_in_paired_hbt_expanded_scope_cpu(
    int net_id,
    const vector<pair<int, int>> &pairs,
    const vector<unsigned char> &layer_mask) {
    if (pairs.empty()) return false;
    for (const auto &p : pairs)
        if (!stage3_route_pair_in_paired_hbt_expanded_scope_cpu(
                net_id, p.first, p.second, layer_mask))
            return false;
    return true;
}

#endif  // F3DGR_HBT_STAGE3_PAIR_SCOPE_PART
