/**
 * @file analysis.hpp
 * @brief Adapt a decoded CDM to separate delivery evidence and local numerical estimates.
 * @author Watson
 */
#pragma once

#include <conjkit/encounter.hpp>
#include <conjkit/io/products.hpp>
#include <conjkit/pc.hpp>
#include <conjkit/reporting/near_earth.hpp>

#include <string_view>

/// @brief Ground-only comparison of public criteria and local short-encounter models.
namespace conjkit::analysis {

/// @brief Host archive metadata and independently resolved UTC offsets.
struct Delivery {
    ProviderObservation record; ///< Archive keys and flags for this message and revision.
    std::optional<ScreenEvidence>
        screen;                         ///< Eligibility supplied by the upstream screening service.
    std::optional<Instant> screened_at; ///< Screening epoch, if documented.
    std::chrono::seconds creation_offset; ///< TAI minus UTC at creation.
    std::chrono::seconds tca_offset;      ///< TAI minus UTC at reported closest approach.
};

/// @brief Exclusive source and interpretation of a dimensionless per-object scale.
enum class Scale {
    supplied_covariance, ///< Use only the caller's covariance multiplier.
    provider_covariance, ///< Use only the provider token as a covariance multiplier.
    provider_sigma       ///< Square the provider token to obtain the covariance multiplier.
};

/// @brief Trace the selected convention and its application to one unscaled RTN block.
struct AppliedScale {
    Scale convention; ///< Selected source and interpretation.
    double input;     ///< Original caller or provider multiplier.
    double factor;    ///< Applied covariance multiplier.
};

/// @brief Explicit modeling choices for the independent estimate.
struct Model {
    std::array<double, 2>
        covariance_factors;           ///< Positive covariance multipliers for objects 1 and 2.
    encounter::Dependence dependence; ///< Cross-covariance, if supplied, is already scaled.
    encounter::Limits limits;         ///< Validity limits for straight-line projection.
    double combined_radius_m;         ///< Combined exclusion radius in meters.
    std::array<Scale, 2> scaling{};   ///< Provider modes require the caller multiplier to be one.
};

/// @brief Failures while converting a decoded message for analysis.
enum class Error {
    bad_epoch,          ///< A supplied time conversion was invalid.
    unsupported_frame,  ///< A frame requires a separate transformation.
    missing_covariance, ///< One or both RTN covariance blocks are absent.
    invalid_scale,      ///< A covariance multiplier is invalid.
    invalid_radius      ///< A positive finite exclusion radius is required.
};

/// @brief Name an analysis failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::bad_epoch:
        return "bad_epoch";
    case Error::unsupported_frame:
        return "unsupported_frame";
    case Error::missing_covariance:
        return "missing_covariance";
    case Error::invalid_scale:
        return "invalid_scale";
    case Error::invalid_radius:
        return "invalid_radius";
    }
    return "unknown";
}

/// @brief Retain the original error domain for projection failures.
using Failure = std::variant<Error, encounter::Error>;

/// @brief Results for two different regions over the same projected distribution.
struct Estimates {
    encounter::Prepared geometry;                ///< Projected state and TCA adjustment.
    std::expected<pc::Estimate, pc::Error> disk; ///< Circular Gaussian estimate or numerical fault.
    std::expected<pc::Estimate, pc::Error>
        square;                            ///< Principal-square diagnostic or numerical fault.
    std::array<AppliedScale, 2> scaling{}; ///< Factors used for OBJECT1 and OBJECT2, in that order.
};

/**
 * @brief Preserve the provider's exact miss and Pc for public reporting replay.
 * @param cdm Original decoded observation.
 * @param delivery Archive identity, screening evidence and time conversions.
 * @return Independent reporting input, or a fault for invalid time or identity.
 */
[[nodiscard]] Result<ProviderEvent> observation(const io::Cdm& cdm,
                                                const Delivery& delivery) noexcept;

/**
 * @brief Compute the local models without using the CDM's reported miss or probability.
 * @param cdm Decoded states and RTN covariances at the supplied TCA.
 * @param tca_offset TAI minus UTC at the supplied TCA.
 * @param model Explicit covariance scaling, correlation, projection limits and radius.
 * @return Separate estimates and diagnostics or an input or geometry error.
 * @pre The caller has assessed the short-encounter assumptions and covariance provenance.
 */
[[nodiscard]] std::expected<Estimates, Failure>
estimate(const io::Cdm& cdm, std::chrono::seconds tca_offset, const Model& model) noexcept;

} // namespace conjkit::analysis
