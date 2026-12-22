/**
 * @file tiles.hpp
 * @brief Bound sparse geometric screening and reconcile independently scheduled time tiles.
 * @author Watson
 */
#pragma once
#include <conjkit/orbital_fleet.hpp>
#include <conjkit/io/trajectory.hpp>
#include <memory>
#include <functional>
#include <string_view>
#include <variant>

/// @brief Host geometry only. Every pair still needs a separate risk assessment.
namespace conjkit::tiles {
/// @brief Structural or execution failure. No complete result is returned on failure.
enum class Error {
    invalid_plan, ///< Invalid source, profile, grid or policy.
    invalid_tile, ///< Ordinal outside the frozen roster.
    budget,       ///< Pair, source or output capacity exhausted.
    stale,        ///< Packet belongs to a different catalog or policy.
    missing,      ///< At least one required time tile is absent.
    conflict,     ///< Retry or packet contents do not match replay.
    interrupted   ///< Cancellation before reconciliation.
};

/// @brief Name a tiles failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_plan:
        return "invalid_plan";
    case Error::invalid_tile:
        return "invalid_tile";
    case Error::budget:
        return "budget";
    case Error::stale:
        return "stale";
    case Error::missing:
        return "missing";
    case Error::conflict:
        return "conflict";
    case Error::interrupted:
        return "interrupted";
    }
    return "unknown";
}

/// @brief A failure of the tiles, of the scheduler they run, or of a source they index.
/// @details A scheduler failure is its own error, so an unsupported floating-point
/// environment is not reported as an invalid plan. A rejected source is the issue that
/// names it.
using Failure = std::variant<Error, schedule::Error, trajectory::Issue>;

/// @brief Borrow source stencils and supply the reporting grid independently of source knots.
struct Plan {
    std::span<const trajectory::Source> sources; ///< OEM inputs with original model errors.
    io::OffsetTable offsets;                     ///< Pinned UTC schedule, required only for OEMs.
    trajectory::Request request;    ///< Domain and per-source or per-pair interval limit.
    std::span<const Instant> edges; ///< TAI reporting boundaries, including the domain endpoints.
    std::span<const std::optional<schedule::Sweep>> volumes; ///< One closed sweep or gap per bin.
    digest::Hash profile;                        ///< External identity of the screening model.
    screen::RefinementOptions options;           ///< Work controls per refined interval.
    std::size_t tile_slabs;                      ///< Maximum reporting bins in one job.
    std::optional<std::uint64_t> protected_id{}; ///< Single primary or all unordered pairs.
    std::size_t max_pair_tiles{100000}; ///< Maximum surviving pairs per job, including gaps.
    std::span<const trajectory::NativeSource> native{}; ///< TAI sources appended in supplied order.
};

/// @brief Outward inertial control hull over the entire tile including all physical uncertainty.
struct Hull {
    std::uint64_t id{};          ///< Source identity.
    Vec3 low{};                  ///< Componentwise lower bounds.
    Vec3 high{};                 ///< Componentwise limits before expanding by the volume support.
    bool bounded{};              ///< False for any unsupported interval or missing enclosure.
    bool covariance_supported{}; ///< True only for complete covariance support on this tile.
};

/// @brief A reporting bin requiring pairwise evaluation after the broad phase.
struct Record {
    std::uint64_t primary{};     ///< Primary archive key in the original pair order.
    std::uint64_t secondary{};   ///< Secondary archive key in the original pair order.
    std::size_t slab{};          ///< Absolute reporting index.
    fleet::Status status{};      ///< Gap or fault takes precedence over a partial hit.
    bool covariance_supported{}; ///< Support only, independent of geometric clearance.
};

/// @brief Exact endpoint of a retained cell without rounding time to a nanosecond.
struct Point {
    Instant low{};     ///< Lower TAI endpoint.
    Instant high{};    ///< Subinterval after splitting at both sources' knots.
    double fraction{}; ///< Dyadic fraction of this subinterval.
};

/// @brief Contiguous possible contact, independent of computational boundaries.
struct Visit {
    std::uint64_t primary{};   ///< Primary archive key in the original pair order.
    std::uint64_t secondary{}; ///< Secondary archive key in the original pair order.
    Point begin{};             ///< Start of retained support.
    Point end{};               ///< Inclusive candidate limits.
    bool confirmed{};          ///< Contact certified somewhere within the candidate.
};

/// @brief One physical contact boundary including both limits and its unique reporting owner.
struct Event {
    std::uint64_t primary{};   ///< Primary archive key in the original pair order.
    std::uint64_t secondary{}; ///< Secondary archive key in the original pair order.
    schedule::Boundary edge{}; ///< Absolute reporting slab index in owner.
};

/// @brief A geometry certificate. Every omitted pair has a strict separating axis on its hulls.
struct Proof {
    std::size_t first{};       ///< First reporting bin.
    std::size_t end{};         ///< Half-open range of reporting bins.
    double radius_m{};         ///< Outward support bound over every orientation on this tile.
    std::vector<Hull> hulls{}; ///< One entry per input object, in input order.
    digest::Hash content{};    ///< Canonical data and outcome digest.
};

/// @brief A single job result. Its contents alone do not establish inventory completeness.
struct Packet {
    std::size_t ordinal{};         ///< Zero-based time tile.
    digest::Hash snapshot{};       ///< Frozen source, profile and policy identity.
    Proof proof{};                 ///< Whole-tile compression of proven exclusions.
    std::vector<Record> records{}; ///< Every surviving pair and reporting bin.
    std::vector<Visit> visits{};   ///< Local possible visits, including split visits.
    std::vector<Event> limits{};   ///< Local endpoints, including one-sided tile boundaries.
};

/// @brief Complete job inventory. Missing geometry is counted explicitly.
struct Study {
    digest::Hash identity{};       ///< Ordered digest of verified certificates and decisions.
    index::Coverage coverage{};    ///< All reporting pair-bins including compressed misses.
    std::vector<Proof> proofs{};   ///< One certificate per time tile.
    std::vector<Record> records{}; ///< Sparse explicit decisions in canonical order.
    std::vector<Visit> visits{};   ///< Reconciled geometric visits, without occupancy estimates.
    std::vector<Event> events{};   ///< Time-ordered contact boundaries within each ordered pair.
};

/// @brief Prepared immutable duty roster. Original source products must remain immutable and alive.
class Inventory {
  public:
    /// @return Exact number of required jobs.
    [[nodiscard]] std::size_t size() const noexcept;
    /// @return Canonical identity of all inputs and controls.
    [[nodiscard]] digest::Hash identity() const noexcept;
    /// @brief Replace selected source revisions while sharing all unaffected source indices.
    /// @param replacements OEMs with matching object keys and newer revisions.
    /// @param native Native replacements with the same rules. Supply at least one product overall.
    /// @return New roster borrowing replacement products or an input failure.
    [[nodiscard]] std::expected<Inventory, Failure>
    overlay(std::span<const trajectory::Source> replacements,
            std::span<const trajectory::NativeSource> native = {}) const;
    /// @brief Compute one independent time tile.
    /// @param ordinal Job number below size().
    /// @return Unreconciled packet or failure.
    [[nodiscard]] std::expected<Packet, Failure> run(std::size_t ordinal) const;
    /// @brief Reject stale, missing or contradictory jobs and independently replay the roster.
    /// @param packets Worker outputs in any order. Exact retries are permitted.
    /// @param stop Cancellation checked before each replay.
    /// @return Reconciled evidence or failure without any completeness claim.
    [[nodiscard]] std::expected<Study, Failure> join(std::span<const Packet> packets,
                                                     const std::function<bool()>& stop = {}) const;
    /// @brief Stream the local roster in canonical order with one active job.
    /// @param stop Cancellation checked between jobs.
    /// @return Reconciled evidence or failure.
    [[nodiscard]] std::expected<Study, Failure> scan(const std::function<bool()>& stop = {}) const;

  private:
    /// @brief Construct only from a validated plan.
    Inventory() = default;
    friend std::expected<Inventory, Failure> prepare(const Plan& plan);
    struct Data;
    std::shared_ptr<const Data> data_{}; ///< Shared immutable source indices.
};

/// @brief Validate source axes once, without expanding a fleet-wide union of state knots.
/// @param plan Supply splits through edges. A changing sweep needs a profile edge at any
///              internal source knot. Fixed profiles permit asynchronous knots.
/// @return Frozen jobs or a structural failure.
/// @pre Strict binary64 with gradual underflow. Keep borrowed products and boundary evidence
///      immutable until the last job and replay have completed.
/// @note A missing covariance never clears risk. A geometry certificate carries no probability.
[[nodiscard]] std::expected<Inventory, Failure> prepare(const Plan& plan);
} // namespace conjkit::tiles
