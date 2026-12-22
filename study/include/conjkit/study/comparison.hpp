/**
 * @file comparison.hpp
 * @brief Evidence assessment and numerical reference verification.
 * @author Watson
 */
#pragma once

#include <conjkit/evidence.hpp>
#include <conjkit/study/errors.hpp>
#include <conjkit/study/measurement.hpp>

#include <optional>
#include <span>

namespace conjkit::study {
/// @brief Independently authorized numerical evidence and its exact assessment epoch.
/// @details The caller supplies the expected domain separately from the submitted record.
struct Support {
    const evidence::Scope& expected; ///< Requested ordered pair, model and complete time window.
    const evidence::Record& actual;  ///< Separately identified result and provenance.
    Instant as_of;                   ///< Information cutoff for this assessment.
};
/// @brief Diagnostic priority and qualified comparisons for a single event.
struct Comparison {
    Match planning{Match::unknown}; ///< Yes when the lower bound reaches the cut.
    Match post{Match::unknown};     ///< Yes when the upper bound is at or below the cut.
    bool high_point{};              ///< At least one comparable estimate reached the planning cut.
    bool disagreement{}; ///< Comparable estimates occupy opposite sides of the planning cut.
    bool review{true};   ///< Point diagnostics alone or an unresolved threshold decision.
};
/// @brief Compare circular point estimates from a single model and event.
/// @param cut Inclusive probability threshold in (0, 1].
/// @param points Nonempty set of scoped disk probabilities.
/// @return Point diagnostics with unknown planning and post-execution decisions, or an error
/// for invalid values, noncircular methods or mismatched scope.
[[nodiscard]] Result<Comparison> assess(CollisionProbability cut,
                                        std::span<const DiskPoint> points) noexcept;

/// @brief Test an independent overlap enclosure against both inclusive thresholds.
/// @param cut Probability threshold in (0, 1].
/// @param support Requested domain and submitted evidence at the assessment epoch.
/// @return Qualified decisions only for current evidence matching the exact request.
[[nodiscard]] Result<Comparison> assess(CollisionProbability cut, Support support) noexcept;

/// @brief Frozen numerical criterion after checking method, revision, quantity and scope.
struct Reference {
    double expected; ///< Independently established target value.
    double absolute; ///< Absolute tolerance.
    double relative; ///< Relative tolerance against the absolute target magnitude.
    bool strict{};   ///< Exclude equality at the tolerance boundary.
};
/// @brief Numeric verification result including the applied bound.
struct Verification {
    double tolerance; ///< Maximum of the two declared tolerance terms.
    bool passed;      ///< False for an absent or out-of-tolerance result.
};
/// @brief Apply a frozen numerical reference without calling the estimator.
/// @param actual Computed value, absent on failure.
/// @param reference Declared finite value and nonnegative tolerances.
/// @return Comparison result or an error for invalid inputs.
[[nodiscard]] Result<Verification> verify(std::optional<double> actual,
                                          Reference reference) noexcept;
} // namespace conjkit::study
