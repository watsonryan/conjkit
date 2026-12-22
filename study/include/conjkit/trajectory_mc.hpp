/**
 * @file trajectory_mc.hpp
 * @brief Estimate the probability of at least one physical contact over a fixed window.
 * @author Watson
 */
#pragma once

#include <conjkit/sampling.hpp>
#include <conjkit/trajectory.hpp>
#include <conjkit/units.hpp>

#include <functional>
#include <string_view>

/// @brief Continuous contact screening of jointly sampled trajectory pairs.
namespace conjkit::trajectory_mc {
/// @brief Failures that prevent a probability estimate for the declared window.
enum class Error {
    invalid_plan,        ///< Invalid count, radius, precision or source.
    incompatible_draw,   ///< Changed objects, time domain, frame or latent dimension.
    incomplete_coverage, ///< At least one requested interval lacks state support.
    invalid_factors,     ///< Invalid mode grid or unsupported nominal stencil.
    source_failure,      ///< A realization could not be generated or normalized.
    unresolved_contact,  ///< The geometric bounds did not decide contact.
    statistics_failure   ///< The confidence calculation failed.
};

/// @brief Name a trajectory mc failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_plan:
        return "invalid_plan";
    case Error::incompatible_draw:
        return "incompatible_draw";
    case Error::incomplete_coverage:
        return "incomplete_coverage";
    case Error::invalid_factors:
        return "invalid_factors";
    case Error::source_failure:
        return "source_failure";
    case Error::unresolved_contact:
        return "unresolved_contact";
    case Error::statistics_failure:
        return "statistics_failure";
    }
    return "unknown";
}

/// @brief One draw shared by both objects, all epochs and any common physical parameters.
struct Draw {
    std::uint64_t index;            ///< Zero-based trial number.
    std::span<const double> normal; ///< Independent standard normals valid only during the call.
};

/// @brief Produce one paired realization, including all dynamics and their error bounds.
/// @details Preserve the ordered archive IDs, frame and full window. Return an error for a
/// failed realization. The evaluator calls the source once per index in ascending order.
using Source = std::function<std::expected<trajectory::Ledger, Error>(const Draw&)>;

/// @brief Fixed trial design. The source determines the joint distribution within a draw.
struct Plan {
    std::uint64_t trials{};    ///< Fixed sample size from 1 through sampling::max_shard_trials.
    std::uint64_t seed{};      ///< Philox key for the shared latent variables.
    std::size_t modes{};       ///< Standard normal coordinates per draw, zero for supplied paths.
    HardBodyRadius combined{}; ///< Sum of both physical radii in meters.
    bool iid{};                ///< Assert independent, identically distributed, unweighted trials.
    double confidence{.95};    ///< Joint central confidence for iid sampling.
    std::optional<double>
        relative_precision{}; ///< Optional fractional interval width target per side.
};

/// @brief Counts include only established contacts. Any failed draw suppresses the estimate.
struct Result {
    std::uint64_t hits{};           ///< Number of draws with at least one contact.
    std::optional<double> fraction; ///< Hits divided by the entire declared count on success.
    std::optional<sampling::Fixed> statistics; ///< Binomial limits only under the iid assumption.
    std::optional<Error> reason; ///< First unresolved draw or statistics failure, if any.
    std::vector<std::expected<bool, Error>> outcomes; ///< Ordered decisions for paired reruns.
    std::optional<TcaWindow> window; ///< Common domain taken from the first available realization.
    std::array<std::uint64_t, 2> ids{};  ///< Ordered archive IDs when a pair was available.
    std::optional<ReferenceFrame> frame; ///< Inertial axes for that domain.
};

/// @brief Screen continuous intervals, counting one hit even if a pair meets repeatedly.
/// @param plan Fixed sample design, with iid set only when justified.
/// @param source Coupled trajectory generator or external ensemble reader.
/// @return A report including failed draws, or an invalid plan before calling the source.
[[nodiscard]] std::expected<Result, Error> run(const Plan& plan, const Source& source);

/// @brief Paired sensitivity to integration or interpolation refinement.
struct Refinement {
    Result baseline;                      ///< Reference numerical settings.
    Result refined;                       ///< Same realizations with tighter numerical settings.
    std::optional<double> delta;          ///< Refined minus baseline contact fraction.
    std::optional<std::uint64_t> changed; ///< Trials with different contact decisions.
    std::optional<sampling::Fixed> disagreement; ///< Binomial estimate for iid paired differences.
};

/// @brief Repeat a fixed design with the same random coordinates in each run.
/// @param plan Common draw count, seed, latent dimension, radii and sampling assumptions.
/// @param baseline Original source.
/// @param refined Source with the same physical realizations in the same order and tighter
/// settings.
/// @return Both runs, with differences only when all decisions are resolved and comparable.
/// @note The caller must preserve the physical model and draw mapping. Observed agreement
/// measures sensitivity to this refinement and cannot bound the true trajectory error.
[[nodiscard]] std::expected<Refinement, Error> refine(const Plan& plan, const Source& baseline,
                                                      const Source& refined);

/// @brief One joint square-root column at each object's original epochs in the nominal axes.
/// @details Positions are displacements in meters and velocities are their rates in m/s.
using Mode = std::array<std::vector<trajectory::NativeSample>, 2>;

/// @brief Construct a Gaussian process on the original trajectory stencils.
/// @param nominal Two continuous tracks with the requested coverage and original samples.
/// @param modes Complete joint error factor. One scalar per column is shared for the entire draw.
/// @return An owning generator for run() or a coverage, grid or model error.
/// @details The model is the interpolant of the perturbed knots. Covariance at any two knots
/// is F(t) F(u)^T. Embedded marginal covariances are not added. For dynamical error bounds or
/// nonlinear propagation supply a Source directly.
[[nodiscard]] std::expected<Source, Error> gaussian(const trajectory::Ledger& nominal,
                                                    std::vector<Mode> modes);
} // namespace conjkit::trajectory_mc
