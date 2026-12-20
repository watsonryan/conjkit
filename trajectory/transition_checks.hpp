/**
 * @file transition_checks.hpp
 * @brief Internal binary64 comparisons of one-sided Cartesian jumps.
 * @author Watson
 */
#pragma once
#include <conjkit/trajectory.hpp>

namespace conjkit::trajectory::detail {
/// @brief Compute the Euclidean norm of the signed jump residual, rounded outward once.
/// @param left Earlier position or velocity.
/// @param right Later position or velocity in the same frame.
/// @param expected Declared change in the same SI units.
/// @return Smallest binary64 upper bound, or infinity on overflow or nonfinite input.
[[nodiscard]] double jump_residual(const Vec3& left, const Vec3& right,
                                   const Vec3& expected) noexcept;
} // namespace conjkit::trajectory::detail
