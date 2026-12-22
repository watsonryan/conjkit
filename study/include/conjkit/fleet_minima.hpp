/**
 * @file fleet_minima.hpp
 * @brief Find every local minimum of nominal separation for one pair or for a whole fleet.
 * @author Watson
 */
#pragma once

#include <conjkit/pair_screen.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace conjkit::pair_screen {
/// @brief One estimated local minimum, independent of how many visits the screen contains.
struct LocalMinimum {
    Instant tca{};       ///< Time rounded to the nearest nanosecond for output only.
    double miss_m{};     ///< Center-to-center separation in meters.
    double speed_mps{};  ///< Relative speed in m/s, using the right-hand limit at a cusp.
    Vec3 position_m{};   ///< Secondary minus primary position in meters.
    Vec3 velocity_mps{}; ///< Secondary minus primary velocity in m/s.
    std::array<CartesianState, 2> states{}; ///< Both inertial Cartesian states in SI units.
    std::array<std::optional<CartesianCovariance>, 2> covariances{}; ///< Inertial SI matrices.
    std::array<Reason, 2> covariance_reason{};  ///< Cause of each absent matrix, or Reason::none.
    std::array<std::optional<Vec3>, 2> rtn_m{}; ///< Other object in each body's own RTN frame.
    std::optional<double> pc{}; ///< Local disk probability, including a computed zero.
    Reason pc_reason{};         ///< Cause of an absent local estimate, or Reason::none.
    std::optional<pc::CovarianceAudit>
        covariance_audit{}; ///< Projected variance decision for the local method.
};

/// @brief Nominal geometry and any unclassified intervals on one common time grid.
struct Minima {
    std::vector<LocalMinimum> events; ///< Local minima within the requested radius, in time order.
    std::vector<Gap> gaps;            ///< Explicit barriers to complete event enumeration.
    std::size_t pruned{};             ///< Slabs rejected using disjoint position bounds.
};

/**
 * @brief Enumerate local minima of one normalized pair on its original common time grid.
 * @details Unlike evaluate(), which proves one minimum per visit, this reports every strict
 * nominal minimum inside the sphere, including several within one continuous visit.
 * @param ledger Two tracks in the same inertial frame.
 * @param request Sphere radius and optional single probability method. Leave methods empty.
 * @return Nominal minima and any unclassified time intervals.
 */
[[nodiscard]] Minima minima(const trajectory::Ledger& ledger, const Request& request);

/**
 * @brief Find every strict nominal minimum inside a search sphere on consecutive common slabs.
 * @details A clipped endpoint counts only if stationary and locally minimal on its available
 * side. A flat range inside the sphere or exhausted isolation budget leaves an explicit gap.
 * @param edges Increasing time edges of the common slabs.
 * @param primary Arcs covering the corresponding slabs, possibly wider than those slabs.
 * @param secondary Arcs of the other object in the same inertial axes and order.
 * @param request Positive screening radius and optional single-method controls.
 * @param owned Optional slab to report. Neighboring slabs then supply one-sided limits only.
 * @return Ordered estimates and diagnostics, independent of visit coalescing.
 */
[[nodiscard]] Minima minima(std::span<const Instant> edges,
                            std::span<const trajectory::Arc> primary,
                            std::span<const trajectory::Arc> secondary, const Request& request,
                            std::optional<std::size_t> owned = {});
} // namespace conjkit::pair_screen

/// @brief All-pairs search for local minima over one time tile of a fleet.
namespace conjkit::fleet_minima {
/// @brief One trajectory file and the physical properties of its object.
struct Source {
    std::string id;                   ///< Satellite designator.
    std::string file;                 ///< Path relative to the input root.
    std::optional<double> radius_m{}; ///< Per-object hard-body radius in meters.
    std::optional<Vec3> box_m{}; ///< Radial, transverse and normal half widths in meters, absent
                                 ///< for secondary only.
    double bound_m{}; ///< Optional expansion of the box's derived enclosing radius in meters.
    std::optional<std::size_t> group{}; ///< Only equal explicit labels suppress a pair.

    /// @return Enclosing radius in meters, zero for secondary only, or no value for invalid widths.
    [[nodiscard]] std::optional<double> enclosing_radius() const noexcept;
};

/// @brief One nonempty slice of a source, with a one-interval halo on either side.
struct Slice {
    std::size_t source{};              ///< Index in the roster.
    std::vector<Instant> edges;        ///< Original normalized breakpoints.
    std::vector<trajectory::Arc> arcs; ///< Original state and covariance supports.
};

/// @brief One physical minimum with both directions of the screening test retained.
struct Event {
    std::array<std::string, 2> ids;   ///< Catalog designators, retained as strings.
    std::array<std::string, 2> files; ///< Paths relative to the ephemeris root.
    std::array<bool, 2> criteria{};   ///< Whether each primary's volume contains the other object.
    Instant tca{};            ///< Closest approach on the selected grid, rounded to the nearest ns.
    double miss_m{};          ///< Nominal center separation in meters.
    double speed_mps{};       ///< Relative speed in meters per second.
    std::optional<double> pc; ///< Local probability where eligible, including computed zero.
    pair_screen::Reason pc_reason{};        ///< Cause of an absent estimate, or Reason::none.
    std::array<CartesianState, 2> states{}; ///< Inertial states in SI at closest approach.
    std::array<std::optional<CartesianCovariance>, 2> covariances; ///< Position or state in SI.
    std::optional<double> combined_radius_m{}; ///< Sum of physical radii when both are known.
    std::optional<pc::CovarianceAudit> covariance_audit{}; ///< Variances used for local Pc.
};

/// @brief One pair of overlapping arcs whose minima could not be classified.
struct Issue {
    std::array<std::string, 2> ids; ///< Catalog designators in roster order.
    Instant begin{};                ///< Start of the common interval.
    Instant end{};                  ///< End of the common interval.
    pair_screen::Reason reason{};   ///< Why the minima could not be classified.
};

/// @brief Structural failure that prevents a complete search.
enum class Error {
    invalid_tile_width, ///< Tile duration is zero or negative.
    invalid_request,    ///< Invalid sphere, estimator or probability controls.
    invalid_source,     ///< Slice points outside the roster or the physical radius is invalid.
    invalid_volume,     ///< A box cannot supply a finite enclosing sphere.
    invalid_slice,      ///< Inconsistent time grid, support, frame or spatial bounds.
    invalid_index       ///< Requested arc is outside the spatial index.
};

/// @brief Give a stable identifier for a failed search.
/// @param error Search error.
/// @return Identifier with static storage or "unknown" for an unrecognized value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_tile_width:
        return "invalid_tile_width";
    case Error::invalid_request:
        return "invalid_request";
    case Error::invalid_source:
        return "invalid_source";
    case Error::invalid_volume:
        return "invalid_volume";
    case Error::invalid_slice:
        return "invalid_slice";
    case Error::invalid_index:
        return "invalid_index";
    }
    return "unknown";
}

/// @brief Search results for one time tile, or for one worker's share of it.
struct Batch {
    std::vector<Event> events; ///< Local minima, in canonical order after merge().
    std::size_t refined{};     ///< Overlapping interval pairs submitted to the stationary search.
    std::size_t unresolved{};  ///< Unclassified overlaps plus one per failed search or query.
    std::vector<Issue> issues; ///< Deterministic sample of unresolved overlaps and causes.
    std::optional<Error> error{}; ///< First structural failure, independent of the issue limit.
};

/// @brief Screening controls shared by every pair in a fleet.
struct Request {
    pair_screen::Request pair{}; ///< Sphere, local Pc method and physical assumptions.
    bool volumes{};              ///< Screen with each Source::box_m instead of the shared sphere.
    std::int64_t tile_ns{600'000'000'000}; ///< Positive tile duration in nanoseconds.
    std::size_t issue_limit{16};           ///< Largest retained sample of unresolved overlaps.
};

/// @brief Floor division for both positive and negative elapsed times.
/// @param t Source instant.
/// @param width Positive tile duration in nanoseconds.
/// @return Unique tile containing the instant on its half-open interval.
[[nodiscard]] constexpr std::int64_t tile_of(Instant t, std::int64_t width) noexcept {
    return t.tai_ns / width - (t.tai_ns % width < 0);
}

/**
 * @brief Spatial index of every available arc that overlaps one time tile.
 * @details Construct once, then call query() for each index below size(). Queries only read
 * the index, so separate threads may run them concurrently into separate batches. The roster
 * and tracks must outlive the index and remain unchanged.
 */
class Search {
  public:
    /**
     * @brief Check the tile and source slices, bound each supported arc and build the hierarchy.
     * @param request Screening controls.
     * @param roster Immutable source metadata.
     * @param tracks Source slices in this tile.
     * @param tile Signed tile number on the time axis.
     * @return A ready index or the first structural error.
     */
    [[nodiscard]] static std::expected<Search, Error> make(const Request& request,
                                                           std::span<const Source> roster,
                                                           std::span<const Slice> tracks,
                                                           std::int64_t tile);
    /// @brief Release the index.
    ~Search();
    /// @brief Transfer the index.
    Search(Search&&) noexcept;
    /// @brief Replace this index with another.
    /// @return This index.
    Search& operator=(Search&&) noexcept;

    /// @return Number of indexed arcs, zero when fewer than two arcs overlap the tile.
    [[nodiscard]] std::size_t size() const noexcept;

    /**
     * @brief Refine every candidate pair owned by one indexed arc.
     * @details The arc with the later start owns an overlap, so visiting each index once
     * reports each pair of overlapping arcs once.
     * @param index Position below size(). An out-of-range position records Error::invalid_index.
     * @param[in,out] batch Caller-owned results for this thread.
     */
    void query(std::size_t index, Batch& batch) const;

  private:
    struct Data;
    /// @brief Adopt a fully constructed index.
    /// @param data Validated index and references to caller-owned inputs.
    explicit Search(std::unique_ptr<const Data> data) noexcept;
    std::unique_ptr<const Data> data_; ///< Entries, hierarchy and borrowed inputs.
};

/**
 * @brief Combine per-thread batches of one tile into canonical order.
 * @param parts Batches filled by Search::query.
 * @param issue_limit Largest retained sample of unresolved overlaps.
 * @return Events ordered by time, designators and files, with summed counts.
 */
[[nodiscard]] Batch merge(std::vector<Batch> parts, std::size_t issue_limit);

/**
 * @brief Compare all supported source arcs whose overlap starts in one tile, on this thread.
 * @param request Screening controls.
 * @param roster Immutable source metadata.
 * @param tracks Source slices in this tile.
 * @param tile Signed tile number on the time axis.
 * @return Ordered events and unresolved counts. A failed construction sets Batch::error and
 * increments Batch::unresolved even when diagnostics are disabled.
 */
[[nodiscard]] Batch search(const Request& request, std::span<const Source> roster,
                           std::span<const Slice> tracks, std::int64_t tile);
} // namespace conjkit::fleet_minima
