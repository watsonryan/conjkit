/**
 * @file trajectory.hpp
 * @brief Align propagated states, covariances and validity windows on one TAI grid.
 * @author Watson
 */
#pragma once

#include <conjkit/digest.hpp>
#include <conjkit/motion.hpp>
#include <conjkit/trajectory/states.hpp>
#include <conjkit/trajectory/covariance.hpp>

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

/// @brief Immutable ground analysis inputs shared by contact and probability calculations.
namespace conjkit::trajectory {

namespace detail {
struct Builder;
}

/// @brief Availability of geometry or covariance on a single interval.
enum class Status {
    available,                 ///< Both original endpoints are available on this interval.
    outside_product,           ///< No source samples span this part of the request.
    gap,                       ///< Interior break between separate source blocks.
    outside_usable_window,     ///< Samples provide interpolation padding only.
    outside_validity,          ///< Caller validity excludes this interval.
    unsupported_frame,         ///< Frame conversion is required.
    unsupported_interpolation, ///< Declared source method has no supported stencil.
    spacing_limit,             ///< Original pair too far apart, regardless of clipping.
    missing_covariance,        ///< No bracketing covariance samples on this source block.
    invalid_covariance,        ///< Nonfinite or asymmetric covariance endpoint.
    arithmetic_range           ///< Position polynomial or error bounds out of range.
};

/// @brief Name the reason an interval is unusable.
/// @param status Geometry or covariance disposition of one interval.
/// @return Stable identifier with static storage, or an empty string for usable support.
[[nodiscard]] constexpr std::string_view status_reason(Status status) noexcept {
    constexpr std::string_view names[]{"",
                                       "outside_product",
                                       "gap",
                                       "outside_usable_window",
                                       "outside_validity",
                                       "unsupported_frame",
                                       "unsupported_interpolation",
                                       "spacing_limit",
                                       "missing_covariance",
                                       "invalid_covariance",
                                       "arithmetic_range"};
    static_assert(std::size(names) == static_cast<unsigned>(Status::arithmetic_range) + 1);
    const auto index = static_cast<unsigned>(status);
    return index < std::size(names) ? names[index] : std::string_view{"unknown"};
}

/// @brief Structural failures precluding a consistent ledger.
enum class Error {
    invalid_request,        ///< Empty domain, unsupported axes, bad spacing or split policy.
    invalid_identity,       ///< Missing object identity, duplicate object or zero revision.
    invalid_product,        ///< Unordered, nonfinite or contradictory source metadata.
    invalid_epoch,          ///< UTC conversion failed under the supplied offset schedule.
    invalid_bounds,         ///< Missing provenance or negative or nonfinite model errors.
    interval_limit,         ///< Merged grid exceeds the caller's interval limit.
    position_discontinuity, ///< One-sided positions disagree beyond the representation budget.
    velocity_discontinuity, ///< The physical velocity change disagrees with supplied evidence.
    invalid_boundary,       ///< The boundary declaration is inconsistent with its source blocks.
    stale,                  ///< Frozen input identity differs from the requested one.
    unsupported_environment ///< Arithmetic prerequisites are unavailable.
};

/// @brief Name a trajectory failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_request:
        return "invalid_request";
    case Error::invalid_identity:
        return "invalid_identity";
    case Error::invalid_product:
        return "invalid_product";
    case Error::invalid_epoch:
        return "invalid_epoch";
    case Error::invalid_bounds:
        return "invalid_bounds";
    case Error::interval_limit:
        return "interval_limit";
    case Error::position_discontinuity:
        return "position_discontinuity";
    case Error::velocity_discontinuity:
        return "velocity_discontinuity";
    case Error::invalid_boundary:
        return "invalid_boundary";
    case Error::stale:
        return "stale";
    case Error::unsupported_environment:
        return "unsupported_environment";
    }
    return "unknown";
}

/// @brief The input that normalization rejects first.
/// @details The error of normalize(). It compares equal to an Error exactly when that error
/// is its reason, so a caller that needs only the class of the failure writes
/// `result == std::unexpected(Error::invalid_product)`.
struct Issue {
    Error reason{};                        ///< Contract that the input violates.
    std::optional<std::uint64_t> object{}; ///< Source at fault, absent for a fault of the request.
    std::optional<Instant> epoch{};        ///< Boundary between source blocks, for a rejected join.
    double residual{};  ///< Size of a discontinuity in meters or meters per second, else zero.
    double allowance{}; ///< Allowed size in the same units, else zero.

    /// @brief Compare the reason of an issue with an error.
    /// @param issue Rejected input.
    /// @param error Error to compare with the reason.
    /// @return True if the issue was raised for that error.
    [[nodiscard]] friend constexpr bool operator==(const Issue& issue, Error error) noexcept {
        return issue.reason == error;
    }
    /// @brief Compare every field of two issues.
    /// @return True if both describe the same rejected input.
    [[nodiscard]] friend bool operator==(const Issue&, const Issue&) = default;
};

/// @brief Borrow a product together with its archive identity and physical error contract.
/// @tparam Product A product carrying ordered trajectory segments.
template <class Product> struct ProductSource {
    const Product& product;              ///< Product must remain alive until normalization returns.
    std::uint64_t id{};                  ///< Unique, positive archive object ID.
    std::uint64_t revision{};            ///< Positive version of this product.
    std::optional<TcaWindow> validity{}; ///< Additional inclusive TAI validity limits.
    std::optional<MotionBounds> error{}; ///< Uniform bounds for each original sample pair.
    digest::Hash bounds_provenance{};    ///< Nonzero identity of the supplied physical bounds.
    std::span<const Instant> impulses{}; ///< Ordered TAI burns at boundaries between source blocks.
    std::span<const Boundary> boundaries{}; ///< Explicit joins instead of legacy impulse times.
};

/// @brief Source whose TAI epochs need no time conversion.
using NativeSource = ProductSource<NativeProduct>;
/// @brief Domain, model selection for undeclared blocks and reproducibility requirements.
struct Request {
    Instant begin{};                        ///< Inclusive start in TAI.
    Instant end{};                          ///< Inclusive stop in TAI.
    Frame frame{};                          ///< Common GCRF or EME2000 axes.
    std::chrono::nanoseconds max_spacing{}; ///< Maximum spacing before merging or clipping.
    std::size_t max_intervals{1024}; ///< Maximum number of intervals, including unavailable spans.
    std::vector<Instant> splits{};   ///< Additional TAI edges for shape changes or aligned studies.
    std::optional<digest::Hash> expected_identity{}; ///< Require this exact frozen input identity.
    Profile default_profile{Profile::cubic}; ///< Only for blocks without an interpolation label.
};

/// @brief The complete original stencil, even if only part of the span is usable.
/// @tparam T SI state or Cartesian state covariance.
template <class T> struct Support {
    std::size_t first{};        ///< Index of the earlier sample in its original segment.
    Instant begin{};            ///< Unclipped TAI epoch of the earlier sample.
    Instant end{};              ///< Unclipped TAI epoch of the later sample.
    std::array<T, 2> samples{}; ///< Original values in source order without resampling.
};

/// @brief One source's closed interval on the common grid, with one-sided endpoint limits.
struct Arc {
    Status status{Status::outside_product};               ///< Geometry disposition.
    Status covariance_status{Status::missing_covariance}; ///< Covariance support, before dynamics.
    Frame frame{};                   ///< Original segment axes, when supported by a source segment.
    std::size_t segment{};           ///< Zero-based segment index when present.
    Profile profile{};               ///< Actual position model or unsupported declaration.
    unsigned degree{};               ///< Effective polynomial degree or zero when unknown.
    bool declared{};                 ///< True if the source provided an interpolation method.
    Support<CartesianState> state{}; ///< Original physical velocities and positions.
    Support<CartesianCovariance>
        covariance{};                ///< Independent source bracket in Cartesian SI units.
    std::array<Vec3, 4> control_m{}; ///< Absolute Bernstein positions on this restricted interval.
    double control_roundoff_m{};     ///< Upper bound on each control's Euclidean rounding error.
    std::optional<MotionBounds> error{}; ///< Physical bounds including rounding, if known.
    bool impulse_at_start{};             ///< Right limit of a nonsmooth join, including a reset.
};

/// @brief Original synchronized sample outside a clipped window, for interpolation only.
struct Padding {
    std::size_t segment{}; ///< Original segment, which bounds interpolation support.
    std::size_t index{};   ///< Original state index within that segment.
    NativeSample sample{}; ///< Supplied Cartesian state and epoch.
    Matrix6 covariance{};  ///< Supplied full covariance in the same frame and at the same epoch.
};

/// @brief Frozen source identity and one entry per interval, including gaps.
struct Track {
    std::uint64_t id{};                    ///< Archive object identifier.
    std::uint64_t revision{};              ///< Archive product version.
    std::string object_id{};               ///< Provider's object identifier.
    digest::Hash provenance{};             ///< Product, model, time and bound identity.
    digest::Hash bounds_provenance{};      ///< Supplied uncertainty contract identity, if any.
    std::optional<TcaWindow> validity{};   ///< Additional caller validity in TAI.
    std::size_t position_covariances{};    ///< Original 3×3 samples, including any padding.
    std::size_t state_covariances{};       ///< Original 6×6 samples, including any padding.
    std::vector<Arc> arcs{};               ///< Same index as the lower edge in Ledger::edges().
    std::vector<Transition> transitions{}; ///< Original one-sided evidence before clipping.
    std::optional<Instant> created{};      ///< Creation if supplied and resolvable.
    digest::Hash producer{};        ///< Original header originator digest, empty when unspecified.
    digest::Hash product{};         ///< Raw OEM digest or canonical in-memory source identity.
    bool verified{};                ///< Raw decoding agrees, or in-memory input with no raw bytes.
    std::vector<Padding> padding{}; ///< Up to three neighboring knots per clipped segment edge.
};

/// @brief Owning, read-only normalized domain independent of caller storage.
class Ledger {
  public:
    /// @return Distinct TAI edges, including the requested start and stop.
    [[nodiscard]] std::span<const Instant> edges() const noexcept { return edges_; }
    /// @return Sources in the order supplied to normalize().
    [[nodiscard]] std::span<const Track> tracks() const noexcept { return tracks_; }
    /// @return The selected domain, model and work limits.
    [[nodiscard]] const Request& request() const noexcept { return request_; }
    /// @return Frozen identity of the ordered input products, policy and resolved grid.
    [[nodiscard]] digest::Hash identity() const noexcept { return identity_; }

  private:
    /// @brief Reserve construction for validated inputs.
    Ledger() = default;
    friend struct detail::Builder;
    Request request_{};            ///< Owned copy of the policy.
    std::vector<Instant> edges_{}; ///< Monotone time boundaries.
    std::vector<Track> tracks_{};  ///< Owned support and controls.
    digest::Hash identity_{};      ///< Reproducible identity for downstream evidence.
};

/// @brief Freeze a fleet of already propagated SI trajectories on a common TAI grid.
/// @param sources Native products and their archive and boundary evidence.
/// @param request TAI interval, interpolation settings and work limits.
/// @return Owning normalized tracks, or the first input that fails validation.
[[nodiscard]] std::expected<Ledger, Issue> normalize(std::span<const NativeSource> sources,
                                                     const Request& request);

} // namespace conjkit::trajectory
