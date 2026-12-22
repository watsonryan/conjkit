/**
 * @file rescreen.hpp
 * @brief Compare supplied replacement trajectories with a nominal linear fleet screen.
 * @author Watson
 */
#pragma once

#include <conjkit/index.hpp>

#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string_view>
#include <variant>
#include <vector>

/// @brief Geometric comparison of supplied candidate and dispersion trajectories.
namespace conjkit::rescreen {

/// @brief One complete replacement for the protected track on the shared time grid.
struct Variant {
    std::uint64_t id; ///< Nonzero study identifier unique among all variants.
    std::optional<std::uint64_t>
        candidate_id;         ///< Parent candidate of a dispersion, empty for a candidate.
    fleet::Track replacement; ///< Same protected object ID and one state or gap per slab.
};

/// @brief Structural study errors independent of individual state or geometry failures.
enum class Error {
    protected_required,     ///< Nominal plan lacks a selected primary.
    empty_variants,         ///< No replacement trajectory was supplied.
    invalid_id,             ///< Zero is reserved and cannot identify a variant.
    duplicate_id,           ///< More than one variant has the same ID.
    bad_parent,             ///< A dispersion must reference an existing candidate directly.
    wrong_object,           ///< A replacement would change the protected object ID.
    wrong_size,             ///< A replacement does not have one slot for each shared time slab.
    unsupported_environment ///< Split enclosure requires rounding to nearest and gradual underflow.
};

/// @brief Name a rescreen failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::protected_required:
        return "protected_required";
    case Error::empty_variants:
        return "empty_variants";
    case Error::invalid_id:
        return "invalid_id";
    case Error::duplicate_id:
        return "duplicate_id";
    case Error::bad_parent:
        return "bad_parent";
    case Error::wrong_object:
        return "wrong_object";
    case Error::wrong_size:
        return "wrong_size";
    case Error::unsupported_environment:
        return "unsupported_environment";
    }
    return "unknown";
}

/// @brief Study validation failures or structural failures from the underlying fleet scan.
using Failure = std::variant<Error, fleet::Error>;

/// @brief Change in contact status for one pair on one closed time slab.
enum class Change {
    unconfirmed,    ///< Replacement row is a gap, fault or unresolved contact.
    introduced_hit, ///< Contact in the replacement, proven outside in the nominal scan.
    repeated_hit,   ///< Both trajectories have contact on this pair-slab.
    unknown_history ///< Contact in the replacement, inconclusive nominal geometry or missing data.
};

/// @brief A retained replacement record and its comparison with the original trajectory.
struct Row {
    fleet::Record
        record; ///< Replacement geometry and diagnostics with slab-local time offsets in seconds.
    fleet::Status
        nominal_status; ///< Original disposition for the same primary, secondary and slab.
    Change change;      ///< Comparison based only on the two geometric dispositions.
};

/// @brief Full accounting and retained geometry for one variant in the study.
struct Scenario {
    std::uint64_t id;                          ///< Study identifier of this variant.
    std::optional<std::uint64_t> candidate_id; ///< Optional parent candidate ID for a dispersion.
    index::Coverage coverage;  ///< All requested pair-slabs, including proven misses.
    std::vector<Row> retained; ///< Every non-outside row, ordered by slab then secondary ID.
    std::size_t new_hits{}; ///< New pair-slab hits. A shared endpoint can contribute to two slabs.
};

/// @brief Owned inventory of nominal and replacement results for one fixed catalog.
struct Result {
    std::uint64_t protected_id;               ///< Common primary object ID.
    std::vector<std::uint64_t> secondary_ids; ///< All secondary object IDs in ascending order.
    std::vector<double> edges_s; ///< Closed slab boundaries in seconds from the shared origin.
    screen::Volume volume;       ///< Same fixed-axis screening dimensions in meters for every scan.
    index::Result
        nominal; ///< Original counts and non-outside rows ordered by slab then secondary ID.
    std::vector<Scenario> variants; ///< Replacement results in caller order.
};

/**
 * @brief Screen the nominal primary and each replacement against all unchanged secondaries.
 * @param plan Single-primary catalog and common grid of independent linear time slabs.
 * @param variants Complete alternative primary trajectories, including any dispersion cases.
 * @return All scenarios or one structural failure. Gaps and kernel faults remain in the output.
 * @throws std::bad_alloc If host storage is exhausted.
 * @throws std::length_error If a required container exceeds its maximum size.
 * @pre Use stable strict binary64 arithmetic and immutable input data throughout the call.
 * @pre All states use the same inertial axes, time origin and scale, meters and meters per second.
 * @note Every supplied path includes all modeled motion. No velocity changes are applied.
 */
[[nodiscard]] std::expected<Result, Failure> scan(const fleet::Plan& plan,
                                                  std::span<const Variant> variants);

/**
 * @brief Compare supplied tracks on a finer reporting grid without rounding absolute positions.
 * @param plan Single-primary catalog on the original common grid, in meters and seconds.
 * @param variants Complete alternatives on the original grid, with all motion already included.
 * @param times_s Additional report times in seconds within the closed horizon, in any order.
 * @return Comparisons on the sorted union of all edges, or a structural failure.
 * @pre Inputs are immutable and use a common inertial frame, time scale and origin.
 * @note Tests every pair on every interval. Split points never alter the supplied motion.
 *       Arithmetic bounds can leave near-boundary contacts unresolved.
 */
[[nodiscard]] std::expected<Result, Failure> scan_split(const fleet::Plan& plan,
                                                        std::span<const Variant> variants,
                                                        std::span<const double> times_s);
} // namespace conjkit::rescreen
