/**
 * @file pair_screen.hpp
 * @brief Screen two normalized trajectories and characterize each retained close approach.
 * @author Watson
 */
#pragma once
#include <conjkit/methods.hpp>
#include <conjkit/pair_geometry.hpp>
#include <conjkit/orbital_fleet.hpp>
#include <conjkit/pc.hpp>
#include <conjkit/units.hpp>

#include <array>
#include <expected>
#include <optional>
#include <string_view>
#include <variant>
#include <vector>

/// @brief Nominal pair geometry and optional local collision probability.
namespace conjkit::pair_screen {
/// @brief Circular encounter-plane estimators supported by the pair screen.
enum class Method {
    disk,            ///< Gaussian disk in principal coordinates.
    elrod,           ///< Elrod conditional Gaussian quadrature.
    foster,          ///< Foster circle in miss-aligned coordinates.
    principal_circle ///< Principal-axis circle with adaptive fallback.
};
/// @brief Every pair-screen estimator, in the order of its enumeration.
inline constexpr std::array<Method, 4> all_methods = {Method::disk, Method::elrod, Method::foster,
                                                      Method::principal_circle};

/// @brief Identify a pair-screen estimator in the method registry.
/// @param method Estimator selected for a screen.
/// @return Registry identity, or methods::Method::unknown for an invalid value.
[[nodiscard]] methods::Method registered(Method method) noexcept;

/// @brief Give the short name of an estimator used in options and reports.
/// @param method Estimator selected for a screen.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view method_name(Method method) noexcept {
    switch (method) {
    case Method::disk:
        return "disk";
    case Method::elrod:
        return "elrod";
    case Method::foster:
        return "foster";
    case Method::principal_circle:
        return "principal_circle";
    }
    return "unknown";
}

/// @brief Give the persistent registry name of an estimator, such as conjkit.pc.disk.
/// @param method Estimator selected for a screen.
/// @return Registered name with static storage, empty for an invalid value.
[[nodiscard]] std::string_view method_id(Method method) noexcept;

/// @brief Resolve a short name or a registry name without substitution.
/// @param text Exact, case-sensitive name.
/// @return Estimator, or no value for any other method.
[[nodiscard]] std::optional<Method> find_method(std::string_view text) noexcept;

/// @brief Decision on contact anywhere in the common interval.
enum class Decision {
    inside,       ///< At least one contact.
    outside,      ///< Excluded throughout the window.
    indeterminate ///< Unresolved with no established contact.
};
/// @brief Invalid pair, request or failed screening operation.
enum class Error {
    invalid_input,    ///< Invalid ledger, method or work limits.
    invalid_radius,   ///< Invalid physical or screening radius.
    screening_failure ///< The screen ran and did not return exactly one pair.
};

/// @brief Name a pair screen failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_input:
        return "invalid_input";
    case Error::invalid_radius:
        return "invalid_radius";
    case Error::screening_failure:
        return "screening_failure";
    }
    return "unknown";
}

/// @brief A failure of the pair evaluation or of the screen it runs.
/// @details A screen that cannot run reports its own error, so a fault of the scheduler or of
/// the floating-point environment is not reported as a fault of the pair.
using Failure = std::variant<Error, fleet::Error, schedule::Error>;

/// @brief Parameters for one screening sphere and two spherical objects.
struct Request {
    screen::Sphere sphere;                   ///< Center-to-center screening threshold in meters.
    std::optional<HardBodyRadius> primary;   ///< Primary radius in meters.
    std::optional<HardBodyRadius> secondary; ///< Secondary radius in meters.
    std::optional<Method> method;            ///< Single estimator for Visit::pc.
    bool independent{};                      ///< Caller asserts independent Gaussian errors.
    double minimum_speed_mps{1.};            ///< Minimum relative speed for a local plane estimate.
    screen::RefinementOptions refinement{1.e-6, 40, 8191}; ///< Per-interval work limits.
    std::vector<Method> methods{}; ///< Distinct ordered estimators, mutually exclusive with method.
    bool prepare_plane{};          ///< Also support projection alone for external plane estimators.
    pc::CovariancePolicy covariance_policy{pc::CovariancePolicy::cara}; ///< Named 2D methods only.
};

/// @brief One comparison result at the same projected encounter as the other estimates.
struct Estimate {
    Method method;                          ///< Requested estimator.
    std::optional<CollisionProbability> pc; ///< Local probability when available.
    Reason reason{};                        ///< Reason::none on success, otherwise the cause.
    unsigned evaluations{}; ///< Completed quadrature nodes, zero for a closed form or no estimate.
    double refinement_delta{}; ///< Final absolute change on success, never an error bound.
    bool adaptive_fallback{};  ///< A fixed principal rule fell back to adaptive integration.
    std::optional<pc::CovarianceAudit> covariance{}; ///< Projected variances and clipping policy.
};

/// @brief One connected candidate, possibly containing multiple local extrema.
struct Visit {
    bool confirmed{}; ///< Whether any contact with the screening sphere is established.
    Instant begin{};  ///< First candidate time within the available samples.
    Instant end{};    ///< Last candidate time within the available samples.
    std::optional<TcaWindow> entry; ///< Inward crossing bracket when bounded on both sides.
    std::optional<TcaWindow> exit;  ///< Outward crossing bracket when bounded on both sides.
    std::optional<TcaWindow> tca;   ///< Unique local minimum, when established.
    Reason tca_reason{};            ///< Why the TCA is unavailable, or Reason::none.
    std::optional<double>
        tca_offset_ns;            ///< Estimated offset from the integer midpoint of the bracket.
    std::optional<double> miss_m; ///< Range at the refined time of closest approach.
    std::optional<double> clearance_m; ///< Signed surface clearance at the same time.
    std::optional<Vec3> velocity_mps;  ///< Secondary minus primary in the common inertial frame.
    std::optional<double> speed_mps;   ///< Norm of the relative velocity.
    std::optional<Vec3> rtn_m; ///< Separation in the primary radial, transverse and normal axes.
    std::optional<CollisionProbability> pc; ///< Local probability for Request::method.
    Reason pc_reason{};                     ///< Why the single estimate is absent, or Reason::none.
    std::vector<Estimate> estimates{};      ///< One row for each entry in Request::methods.
    std::optional<pc::Plane> plane{}; ///< Shared relative moments at the corrected local minimum.
    Reason plane_reason{Reason::not_requested};      ///< Reason::none on successful preparation.
    std::optional<pc::CovarianceAudit> covariance{}; ///< Single method's covariance diagnostics.
};

/// @brief Independent decisions about the screening and physical spheres.
struct Result {
    Decision decision{Decision::indeterminate}; ///< Any-time screening decision.
    bool complete{}; ///< All screening intervals and candidate visits classified.
    std::optional<HardBodyRadius> combined; ///< Sum of the supplied object radii.
    std::optional<Decision> contact; ///< Nominal physical contact if both radii were supplied.
    index::Coverage coverage{};      ///< Counts of classified and unclassified intervals.
    std::vector<Gap> gaps;           ///< Unavailable or unresolved intervals.
    std::vector<Visit> visits;       ///< Ordered screening visits and candidates.
};

/// @brief Effect of a proposed trajectory on the any-time screening decision.
enum class Change {
    indeterminate, ///< Either screen is incomplete or undecided.
    inside_both,   ///< Both trajectories enter the screening sphere.
    removed,       ///< Only the nominal trajectory enters it.
    introduced,    ///< Only the proposed trajectory enters it.
    outside_both   ///< Neither trajectory enters it.
};

/// @brief Compare any-visit decisions only over two fully classified windows.
/// @param nominal Screen of the baseline trajectory against one secondary.
/// @param proposed Screen of the alternative trajectory against the same secondary.
/// @return Change in the decision, or indeterminate for incomplete coverage.
[[nodiscard]] constexpr Change change(const Result& nominal, const Result& proposed) noexcept {
    if (!nominal.complete || !proposed.complete || nominal.decision == Decision::indeterminate ||
        proposed.decision == Decision::indeterminate)
        return Change::indeterminate;
    if (nominal.decision == Decision::inside)
        return proposed.decision == Decision::inside ? Change::inside_both : Change::removed;
    return proposed.decision == Decision::inside ? Change::introduced : Change::outside_both;
}

/// @brief Name a change for a report.
/// @param value Result of change().
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view change_name(Change value) noexcept {
    switch (value) {
    case Change::inside_both:
        return "inside_both";
    case Change::removed:
        return "removed";
    case Change::introduced:
        return "introduced";
    case Change::outside_both:
        return "outside_both";
    case Change::indeterminate:
        break;
    }
    return "indeterminate";
}

/// @brief Screen a normalized track pair in ledger order.
/// @param ledger Two tracks with explicit motion bounds on one common time grid.
/// @param request Leave both selectors empty and prepare_plane false for geometry alone. A
/// comparison shares one encounter plane for all methods at each visit.
/// @return A geometric result even when optional statistical evidence is unavailable, or
/// the rejected input, or the failure of the screen.
[[nodiscard]] std::expected<Result, Failure> evaluate(const trajectory::Ledger& ledger,
                                                      const Request& request);
} // namespace conjkit::pair_screen
