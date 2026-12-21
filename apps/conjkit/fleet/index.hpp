/**
 * @file index.hpp
 * @brief Stage common-time searches without materializing an all-pairs ledger.
 * @author Watson
 */
#pragma once
#include "fleet/event.hpp"
#include "fleet/settings.hpp"

namespace conjkit::case_io::tracss {
/// @brief Input metadata retained across time tiles.
struct Source {
    std::string id,               ///< Satellite designator.
        file;                     ///< Path relative to the input root.
    std::optional<double> radius; ///< Per-object hard-body radius in meters.
    std::optional<Vec3> box;      ///< Local radial, transverse and normal half widths in meters.
    double bound{};               ///< Radius of an enclosing sphere for broad-phase rejection.
    std::size_t group{};          ///< First roster index for this spacecraft.
};
/// @brief One nonempty source slice with a one-interval halo on either side.
struct Slice {
    std::size_t source{};              ///< Index in stable path order.
    std::vector<Instant> edges;        ///< Original normalized breakpoints.
    std::vector<trajectory::Arc> arcs; ///< Original state and covariance supports.
};
/// @brief Search results for one time tile.
struct Batch {
    std::vector<Event> events; ///< Local minima in canonical order.
    std::size_t refined{},     ///< Overlapping interval pairs submitted to the stationary search.
        unresolved{};          ///< Overlaps with no conclusive minimum classification.
    json::List issues;         ///< Sample of unresolved pair intervals and causes.
};
/// @brief Compare all supported source arcs whose overlap starts in this tile.
/// @param settings Command controls.
/// @param roster Immutable source metadata.
/// @param tracks Source slices in this tile.
/// @param tile Signed tile number on the time axis.
/// @return Ordered events and unresolved counts.
Batch search(const Settings& settings, std::span<const Source> roster,
             std::span<const Slice> tracks, std::int64_t tile);

/// @brief Floor division for both positive and negative elapsed times.
/// @param t Source instant.
/// @param width Positive tile duration in nanoseconds.
/// @return Unique tile containing the instant on its half-open interval.
inline std::int64_t tile_of(Instant t, std::int64_t width) {
    return t.tai_ns / width - (t.tai_ns % width < 0);
}
} // namespace conjkit::case_io::tracss
