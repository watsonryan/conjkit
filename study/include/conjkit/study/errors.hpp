/**
 * @file errors.hpp
 * @brief Study validation, execution and diagnostic types.
 * @author Watson
 */
#pragma once

#include <conjkit/time.hpp>

#include <cstdint>
#include <expected>
#include <optional>
#include <string_view>

namespace conjkit::study {
/// @brief Case preparation and transaction faults.
enum class Error {
    invalid_input,         ///< Invalid shape, frame, time, limits or work request.
    invalid_inventory,     ///< Duplicate, unknown, unbound or missing input.
    unavailable_revision,  ///< Required product not available at the frozen cutoff.
    invalid_lineage,       ///< Unknown or cyclic parent, duplicate change or missing provenance.
    duplicate_uncertainty, ///< An error component has two statistical owners.
    reference_only = 6,    ///< An external reference has no executable adapter.
    wrong_input,           ///< Method incompatible with the declared source.
    invalid_options,       ///< Unsupported settings or exhausted preparation budget.
    sink_failure,          ///< A destination rejected a result.
    inconsistent_inventory ///< Required output keys differ from the frozen duties.
};
/// @brief Describe a rejected study without losing the typed cause.
/// @param error Preparation or execution error.
/// @return Stable identifier for a host diagnostic.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_input:
        return "invalid_input";
    case Error::invalid_inventory:
        return "invalid_inventory";
    case Error::unavailable_revision:
        return "unavailable_revision";
    case Error::invalid_lineage:
        return "invalid_lineage";
    case Error::duplicate_uncertainty:
        return "duplicate_uncertainty";
    case Error::reference_only:
        return "reference_only";
    case Error::wrong_input:
        return "wrong_input";
    case Error::invalid_options:
        return "invalid_options";
    case Error::sink_failure:
        return "sink_failure";
    case Error::inconsistent_inventory:
        return "inconsistent_inventory";
    }
    return "unknown";
}

/// @brief Native return convention.
/// @tparam T Owning result type.
template <class T> using Result = std::expected<T, Error>;

/// @brief First rejected input, independent of the lifetime of the submitted study.
/// @details The error of a product factory and of prepare(). It compares equal to an Error
/// exactly when that error is its reason, so a caller that needs only the class of the
/// failure writes `result == std::unexpected(Error::invalid_input)`.
struct PreparationIssue {
    Error reason{};                        ///< Contract that the input violates.
    std::string_view input{};              ///< Input field or group with static storage.
    std::optional<std::uint64_t> object{}; ///< Catalog key when a product is implicated.
    std::optional<Instant> epoch{};        ///< Relevant source time in TAI, when known.

    /// @brief Compare the reason of an issue with an error.
    /// @param issue Rejected input.
    /// @param error Error to compare with the reason.
    /// @return True if the issue was raised for that error.
    [[nodiscard]] friend constexpr bool operator==(const PreparationIssue& issue,
                                                   Error error) noexcept {
        return issue.reason == error;
    }
};

/// @brief Return convention of a product factory and of prepare().
/// @tparam T Owning result type.
template <class T> using Checked = std::expected<T, PreparationIssue>;
/// @brief Distinction between a numerical result and an unavailable calculation.
enum class Status {
    computed,                    ///< Numerical result or geometry available.
    reference_only,              ///< External comparison identity only.
    unsupported_method,          ///< No adapter for this source.
    unsupported_dependence,      ///< Independent calculation would be invalid.
    outside_validity,            ///< Validity ended before requested coverage.
    invalid_trajectory,          ///< Supplied track could not be normalized.
    missing_state,               ///< Missing state support.
    missing_covariance,          ///< Missing covariance support.
    invalid_transition,          ///< Rejected boundary or covariance transition.
    unresolved_geometry,         ///< Incomplete geometric classification.
    unresolved_minimum,          ///< No isolated supported minimum.
    rate_failure,                ///< Whole-window integration failed.
    unavailable_plane,           ///< No eligible projected state at this visit.
    calculation_failure,         ///< Native estimator failed.
    missing_velocity_covariance, ///< A full-state calculation received a position marginal.
};
} // namespace conjkit::study
