/**
 * @file pair_analysis.hpp
 * @brief Checked requests for pair geometry, one probability or an ordered comparison.
 * @author Watson
 */
#pragma once

#include <conjkit/encounter.hpp>
#include <conjkit/pair_screen.hpp>

#include <expected>
#include <optional>
#include <span>

namespace conjkit::pair_screen {
/// @brief Physical radii in ledger order. Analysis validates each radius and their sum.
struct BodyRadii {
    HardBodyRadius primary{};   ///< First object.
    HardBodyRadius secondary{}; ///< Second object.
};

/// @brief Optional limits for local probability estimation.
struct AnalysisOptions {
    double minimum_speed_mps{1.}; ///< Positive relative speed threshold in m/s.
    pc::CovariancePolicy covariance_policy{pc::CovariancePolicy::cara}; ///< Named methods only.
    screen::RefinementOptions refinement{1.e-6, 40, 8191}; ///< Work limits per interval.
};

/// @brief Reusable pair analysis with one validated choice of output.
/// @details Each factory validates the request before a ledger is supplied. The probability
/// factories require an explicit assertion of independent position errors.
class Analysis {
  public:
    /// @brief Screen nominal geometry without estimating probability.
    /// @param sphere Positive screening radius covering any supplied hard bodies.
    /// @param radii Optional physical radii for contact and clearance.
    /// @param refinement Work limits per interval.
    /// @return Checked analysis or a radius or refinement error.
    [[nodiscard]] static std::expected<Analysis, Error>
    geometry(screen::Sphere sphere, std::optional<BodyRadii> radii = {},
             screen::RefinementOptions refinement = {1.e-6, 40, 8191});

    /// @brief Request one estimate in Visit::pc.
    /// @param sphere Screening radius covering both hard bodies.
    /// @param radii Physical radii in ledger order.
    /// @param independent Assertion that the position errors are independent.
    /// @param method Estimator for eligible visits.
    /// @param options Encounter and screening settings.
    /// @return Checked analysis or an input error.
    [[nodiscard]] static std::expected<Analysis, Error>
    single(screen::Sphere sphere, BodyRadii radii, encounter::Independent independent,
           Method method, AnalysisOptions options = {});

    /// @brief Request ordered estimates in Visit::estimates.
    /// @param sphere Screening radius covering both hard bodies.
    /// @param radii Physical radii in ledger order.
    /// @param independent Assertion that the position errors are independent.
    /// @param methods Nonempty list of distinct estimators, copied before return.
    /// @param options Encounter and screening settings.
    /// @return Checked analysis or an input error.
    [[nodiscard]] static std::expected<Analysis, Error>
    comparison(screen::Sphere sphere, BodyRadii radii, encounter::Independent independent,
               std::span<const Method> methods, AnalysisOptions options = {});

    /// @brief Screen one pair with the validated settings.
    /// @param ledger Two normalized tracks with motion bounds on one grid.
    /// @return Screen results with per-visit diagnostics or the cause of failure.
    [[nodiscard]] std::expected<Result, Failure> evaluate(const trajectory::Ledger& ledger) const;

  private:
    /// @brief Store a request validated by the selected factory.
    /// @param request Owned settings.
    explicit Analysis(Request request);
    Request request_; ///< Owned request, including any ordered comparison methods.
};
} // namespace conjkit::pair_screen
