/**
 * @file inertial_encounter.hpp
 * @brief Resolve a local study's covariance axes before calling an orbital method.
 * @author Watson
 */
#pragma once
#include <conjkit/multistep.hpp>

namespace conjkit::multistep::detail {
/// @brief Rotate each RTN marginal in its own frame, keeping the inertial cross block intact.
/// @param study Source distribution at a common epoch.
/// @return Hall inputs in inertial axes, or an invalid study for unsupported inputs or axes.
[[nodiscard]] std::expected<hall::Encounter, Error> inertial_encounter(const Study& study) noexcept;
} // namespace conjkit::multistep::detail
