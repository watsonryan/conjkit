/**
 * @file ephemeris.hpp
 * @brief Screen two OEMs over their merged epochs and report intervals without coverage.
 * @author Watson
 */
#pragma once

#include <conjkit/io/products.hpp>
#include <conjkit/refine.hpp>
#include <conjkit/trajectory.hpp>

#include <chrono>
#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <string_view>

/// @brief Pairwise contact analysis of sampled inertial ephemerides.
namespace conjkit::ephemeris {

/// @brief One source product and per-sample time conversions.
struct Product {
    const io::Oem& oem; ///< Earth-centered OEM with ordered sample blocks.
    std::span<const std::chrono::seconds> offsets; ///< TAI minus UTC (s) in sample order.
};

/// @brief Shared frame, source sampling limit and refinement budget.
struct Options {
    io::Frame frame;                      ///< Required GCRF or EME2000 frame for both tracks.
    std::chrono::nanoseconds max_spacing; ///< Maximum spacing of each source sample pair.
    screen::RefinementOptions refinement; ///< Per-interval work and time resolution limits.
};

/// @brief Structural failure invalidating all outputs of one pair analysis.
enum class Error {
    invalid_pair,    ///< Missing or identical object identifiers.
    invalid_product, ///< Missing blocks, unordered or invalid samples, or bad metadata.
    invalid_epoch,   ///< Invalid, missing or inconsistent per-sample UTC conversions.
    invalid_options, ///< Unsupported requested frame or nonpositive spacing limit.
    no_interval,     ///< The union contains no positive-length interval.
    no_storage       ///< The caller did not supply enough interval records.
};

/// @brief Name an ephemeris failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_pair:
        return "invalid_pair";
    case Error::invalid_product:
        return "invalid_product";
    case Error::invalid_epoch:
        return "invalid_epoch";
    case Error::invalid_options:
        return "invalid_options";
    case Error::no_interval:
        return "no_interval";
    case Error::no_storage:
        return "no_storage";
    }
    return "unknown";
}

/// @brief One interval's disposition. Only a refined interval has usable cells.
enum class Status {
    missing_primary,       ///< The primary has a gap or lacks coverage at this edge.
    missing_secondary,     ///< The secondary has a gap or lacks coverage at this edge.
    missing_both,          ///< Neither source spans the interval.
    spacing_limit,         ///< Source spacing exceeds the selected interpolation horizon.
    unsupported_frame,     ///< A source uses different axes from those requested.
    interpolation_failure, ///< The relative control points cannot be formed.
    refinement_failure,    ///< Inspect the per-interval refinement fault.
    refined, ///< An ordered partition, possibly including unresolved cells, is available.
    outside_usable_window,     ///< At least one provider excludes this interval from use.
    unsupported_interpolation, ///< A declared interpolation profile cannot be honored.
    outside_validity           ///< The caller excludes the interval from product validity.
};

/// @brief Coverage of one consecutive pair of merged knots.
struct Interval {
    Instant begin{};                            ///< Inclusive TAI start epoch.
    Instant end{};                              ///< Inclusive TAI end epoch.
    Status status{};                            ///< Analysis result for this interval.
    std::optional<screen::CubicSegment> motion; ///< Rounded relative polynomial when available.
    std::size_t first_cell{};                   ///< Starting index into the caller's cell storage.
    std::optional<screen::Refinement> refinement; ///< Counts for a successful partition.
    std::optional<screen::RefineError> fault;     ///< Fault when refinement failed.
};

/// @brief Work counters for one complete traversal of the merged timeline.
struct Coverage {
    std::size_t intervals{};        ///< Number of interval records in chronological order.
    std::size_t cells{};            ///< Total number of initialized cells.
    std::size_t unavailable{};      ///< Intervals lacking a successful partition.
    std::size_t unresolved_cells{}; ///< Cells with uncertain contact or trend.
    std::size_t limited_cells{};    ///< Unresolved cells stopped by depth, node or capacity limits.
    digest::Hash identity{};        ///< Frozen ledger identity or zero for per-sample offsets.
};

/**
 * @brief Refine the relative trajectory within common usable windows.
 * @param primary First product with resolved time offsets.
 * @param secondary Second product with resolved time offsets.
 * @param volume Fixed centered shape in the requested axes.
 * @param options Required frame, permitted spacing and per-interval refinement limits.
 * @param[out] intervals One record per merged interval, including unusable tails.
 * @param[out] cells Shared output storage for the fractional partitions in chronological order.
 * @return Coverage counts, or a structural error invalidating all output storage.
 * @pre Input data stay fixed and output spans are disjoint from each other and all inputs.
 * @details Unspecified profiles and HERMITE/3 use cubic Hermite position interpolation.
 *          LINEAR and LAGRANGE/1 use position chords. Other profiles remain unavailable.
 *          A usable boundary between samples requires equal bracketing UTC offsets.
 * @note Membership and trend apply only to the cubics defined by the emitted binary64 controls.
 *       Preserve every gap, fault and unresolved cell for further assessment.
 */
[[nodiscard]] std::expected<Coverage, Error> contacts(Product primary, Product secondary,
                                                      const screen::Volume& volume, Options options,
                                                      std::span<Interval> intervals,
                                                      std::span<screen::Cell> cells) noexcept;

/**
 * @brief Refine the same ledger intervals used in the probability study.
 * @param ledger Normalized pair in primary then secondary order.
 * @param volume Centered contact shape in the ledger request's inertial axes.
 * @param options Per-interval geometric resolution and work limits.
 * @param[out] intervals One record per pair of consecutive ledger edges, in the same order.
 * @param[out] cells Caller-owned partition storage shared over all intervals.
 * @return Coverage bound to the ledger identity, or a structural failure.
 * @details Interval i uses arcs[i] of both tracks. Covariance gaps alone do not remove geometry.
 * @pre Input and output spans are disjoint. The ledger remains unchanged for this call.
 * @note The result covers the rounded relative cubic. Use bounded screening to include
 *       physical uncertainty.
 */
[[nodiscard]] std::expected<Coverage, Error> contacts(const trajectory::Ledger& ledger,
                                                      const screen::Volume& volume,
                                                      screen::RefinementOptions options,
                                                      std::span<Interval> intervals,
                                                      std::span<screen::Cell> cells) noexcept;

} // namespace conjkit::ephemeris
