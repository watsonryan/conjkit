/**
 * @file scaling.hpp
 * @brief Sensitivity of projected disk probability to a common covariance multiplier.
 * @author Watson
 */
#pragma once

#include <conjkit/pc.hpp>
#include <conjkit/radius.hpp>

#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string_view>

/// @brief Studies over positive scalar multiples of one fixed encounter-plane covariance.
namespace conjkit::scaling {

/// @brief Request-level faults. Individual disk estimates retain their own pc::Error.
enum class Error : std::uint8_t {
    empty_request,           ///< No covariance multiplier supplied.
    insufficient_storage,    ///< Fewer output rows than requested multipliers.
    unsupported_environment, ///< Rounding mode or subnormal handling incompatible with the study.
    invalid_input,           ///< Nonfinite model data or nonpositive radius supplied to the bound.
    covariance ///< Positive definiteness of the supplied covariance could not be established.
};

/// @brief Name a scaling failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::empty_request:
        return "empty_request";
    case Error::insufficient_storage:
        return "insufficient_storage";
    case Error::unsupported_environment:
        return "unsupported_environment";
    case Error::invalid_input:
        return "invalid_input";
    case Error::covariance:
        return "covariance";
    }
    return "unknown";
}

/// @brief One mass estimate with quadrature diagnostics or a disk evaluation fault.
using Outcome = std::expected<pc::Estimate, pc::Error>;

/// @brief Result at one requested covariance scale.
struct Sample {
    double multiplier{}; ///< Factor multiplying all three covariance entries, dimensionless.
    Outcome estimate{
        std::unexpected(pc::Error::invalid_input)}; ///< Disk mass result at this scale.
};

/// @brief Comparison of sampled disk estimates with the unscaled estimate.
enum class Dilution : std::uint8_t {
    inconclusive,        ///< Insufficient evidence from the requested rows.
    larger_on_shrinking, ///< At least one multiplier below one yielded greater mass than nominal.
    no_sampled_increase  ///< Complete sweep with smaller scales and no larger estimate there.
};

/// @brief Summary of the finite requested grid, independent of the analytic envelope.
struct Study {
    Outcome nominal{std::unexpected(pc::Error::invalid_input)}; ///< Original unscaled disk result.
    std::size_t used{};                      ///< Number of rows written, including failures.
    std::size_t failed{};                    ///< Number of rows with a disk or multiplier error.
    std::optional<std::size_t> sampled_peak; ///< Zero-based index of the first peak, if any.
    Dilution dilution{};                     ///< Comparison for the sampled shrinkage factors.
};

/// @brief Inequality producing the returned bound on Gaussian disk mass.
enum class BoundSource : std::uint8_t {
    unit,       ///< Trivial probability bound of one.
    half_space, ///< Disk lies in a half-plane bounded by a line through the mean.
    density     ///< Uniform bound from disk area and scaled Gaussian peak density on the disk.
};

/// @brief Analytic disk mass bound valid over every positive common covariance multiplier.
struct Bound {
    double probability_upper; ///< Dimensionless upper bound on the modeled mass.
    BoundSource source;       ///< Active inequality.
};

/**
 * @brief Evaluate ordered disk estimates under common scaling of a combined covariance.
 * @param plane Fixed mean in meters and unscaled projected covariance in square meters.
 * @param radius Positive combined hard-body radius in meters.
 * @param multipliers Dimensionless covariance factors. Invalid factors produce failed rows.
 * @param output Caller storage for one result per input factor in the original order.
 * @return Study summary or a request fault before any output is written.
 * @note Only requested scales participate in the sampled peak. The unscaled estimate is separate.
 */
[[nodiscard]] std::expected<Study, Error> sweep(pc::Plane plane, HardBodyRadius radius,
                                                std::span<const double> multipliers,
                                                std::span<Sample> output) noexcept;

/**
 * @brief Bound Gaussian disk mass for all positive multiples of a fixed covariance.
 * @param plane Exact binary64 mean in meters and positive-definite covariance in square meters.
 * @param radius Exact positive binary64 disk radius in meters.
 * @return Model envelope in (0,1] or a validation fault.
 * @note The bound covers a fixed circular region and common scaling of both eigenvalues.
 */
[[nodiscard]] std::expected<Bound, Error> global_bound(pc::Plane plane,
                                                       HardBodyRadius radius) noexcept;

} // namespace conjkit::scaling
