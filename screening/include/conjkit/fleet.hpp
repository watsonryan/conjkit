/**
 * @file fleet.hpp
 * @brief Exhaustively screen a shared schedule of constant-velocity trajectories.
 * @author Watson
 */
#pragma once

#include <conjkit/screen.hpp>
#include <span>
#include <string_view>

/// @brief Deterministic, paged screening of a fixed catalog snapshot.
namespace conjkit::fleet {

/// @brief States at each slab's left endpoint, with explicit gaps.
struct Track {
    std::uint64_t id;                                      ///< Unique nonzero object key.
    std::span<const std::optional<CartesianState>> states; ///< One inertial state or gap per slab.
};

/// @brief Shared time grid and fixed geometry for one run.
struct Plan {
    std::span<const double> edges_s; ///< Increasing seconds from a common origin. Split at changes.
    std::span<const Track> tracks;   ///< Stable order of objects in the snapshot.
    screen::Volume volume;           ///< Fixed axes in the common frame.
    std::optional<std::uint64_t>
        protected_id; ///< Select one primary, or all unordered pairs if empty.
};

/// @brief Disposition of one closed pair-time slab.
enum class Status {
    gap,        ///< One or both trajectories are missing. Retain the interval.
    fault,      ///< The kernel failed. Retain the interval.
    unresolved, ///< Cannot prove presence or absence of contact. Retain the interval.
    hit,        ///< Contact established for the supplied model.
    outside     ///< No contact within this slab for the supplied model.
};

/// @brief One coverage record. Adjacent closed slabs retain both one-sided endpoint states.
struct Record {
    std::uint64_t primary{};   ///< First object key.
    std::uint64_t secondary{}; ///< Second object key.
    std::size_t slab{};        ///< Index of the slab's lower edge in Plan::edges_s.
    Status status{};           ///< Geometric disposition, independent of probability and reporting.
    std::optional<screen::LinearPass> pass; ///< Offsets in seconds from the slab's lower edge.
    std::optional<screen::Error> fault;     ///< Reason for a failed geometric calculation.
};

/// @brief Counts for this page only, with indices into the full inventory.
struct Page {
    std::size_t total{};      ///< Total pair-time records for this plan.
    std::size_t next{};       ///< Resume cursor. All work has been emitted when next equals total.
    std::size_t used{};       ///< Number of initialized records in the output span.
    std::size_t outside{};    ///< Proven geometric misses.
    std::size_t hits{};       ///< Slabs with geometric contact.
    std::size_t unresolved{}; ///< Slabs with inconclusive contact.
    std::size_t missing{};    ///< Slabs with gaps.
    std::size_t faults{};     ///< Slabs with numerical or state errors.
};

/// @brief Structural errors that prevent inventory traversal.
enum class Error {
    invalid_grid,    ///< Fewer than two edges or a nonpositive or nonfinite duration.
    invalid_catalog, ///< Duplicate, absent or zero ID, wrong state count, or fewer than two tracks.
    invalid_volume,  ///< The selected volume is unsupported.
    inventory_overflow, ///< Record count exceeds the index type.
    invalid_cursor,     ///< Cursor exceeds total work.
    no_capacity         ///< Pending work with no output slots.
};

/// @brief Name a fleet failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_grid:
        return "invalid_grid";
    case Error::invalid_catalog:
        return "invalid_catalog";
    case Error::invalid_volume:
        return "invalid_volume";
    case Error::inventory_overflow:
        return "inventory_overflow";
    case Error::invalid_cursor:
        return "invalid_cursor";
    case Error::no_capacity:
        return "no_capacity";
    }
    return "unknown";
}

/**
 * @brief Evaluate each pair in input order, then each of its time slabs chronologically.
 * @param plan Immutable snapshot, fixed axes, common epoch and common time scale.
 * @param cursor Zero for the first page, then the previous Page::next.
 * @param output Caller-owned coverage buffer, disjoint from all inputs.
 * @return Page summary or an error before any writes. Gaps and kernel faults have their own rows.
 * @pre Use an unchanged snapshot for all pages. Each slab defines motion by the binary64
 * differences of its initial states and the binary64 difference of its time edges.
 */
[[nodiscard]] std::expected<Page, Error> scan(const Plan& plan, std::size_t cursor,
                                              std::span<Record> output) noexcept;
} // namespace conjkit::fleet
