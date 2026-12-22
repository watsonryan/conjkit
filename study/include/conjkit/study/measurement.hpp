/**
 * @file measurement.hpp
 * @brief Typed scalar outcomes and event-scoped disk diagnostics.
 * @author Watson
 */
#pragma once

#include <conjkit/digest.hpp>
#include <conjkit/methods.hpp>
#include <conjkit/units.hpp>

#include <variant>

namespace conjkit::study {
/// @brief What a method actually produced.
using Quantity = methods::Quantity;
/// @brief Probability for the region specified by the estimating method.
using ::conjkit::CollisionProbability;
/// @brief Mean number of inward crossings over the full observation window.
struct ExpectedEntryCount {
    double value; ///< Nonnegative count, which can exceed one.
    /// @param other Count over the same window.
    /// @return True for equal binary64 counts.
    constexpr bool operator==(const ExpectedEntryCount& other) const noexcept = default;
};
/// @brief Upper limit under the stated model.
struct ProbabilityUpperBound {
    double value; ///< Dimensionless upper limit in [0, 1].
    /// @param other Bound for the same model.
    /// @return True for equal binary64 bounds.
    constexpr bool operator==(const ProbabilityUpperBound& other) const noexcept = default;
};
/// @brief Observed fraction of successful trials.
struct SampleFraction {
    double value; ///< Hits divided by trials.
    /// @param other Fraction of the same trial population.
    /// @return True for equal binary64 fractions.
    constexpr bool operator==(const SampleFraction& other) const noexcept = default;
};
/// @brief Scalar outcomes with their physical meaning intact.
using Measurement =
    std::variant<CollisionProbability, ExpectedEntryCount, ProbabilityUpperBound, SampleFraction>;

/// @brief Local disk diagnostic for one physical event. Use Row::disk_point for native results.
/// @details Archive adapters must validate the event identity before constructing a point.
struct DiskPoint {
    CollisionProbability probability; ///< Local Gaussian disk mass.
    methods::Method method;           ///< Registered circular estimator.
    digest::Hash scope; ///< Same source, ordered pair, visit, radius and conditioning.
};
} // namespace conjkit::study
