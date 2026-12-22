/**
 * @file relative_cubic.hpp
 * @brief Combine absolute Bernstein trajectories and bound the residual of each subtraction.
 * @author Watson
 */
#pragma once

#include <conjkit/index.hpp>
#include "core/numerics/relative_roundoff.hpp"
#include <algorithm>

namespace conjkit::index::detail {
/// @brief Keep missing or malformed trajectories out of the broad-phase exclusions.
/// @param arc One absolute trajectory on the closed slab.
/// @return True for finite controls and valid position and derivative envelopes.
inline bool usable(const Cubic& arc) {
    const auto& [e, d] = arc.error;
    if (!(e >= 0.) || !std::isfinite(e) || (d && (!(*d >= 0.) || !std::isfinite(*d)))) return false;
    for (const auto& point : arc.control_m)
        for (double x : point)
            if (!std::isfinite(x)) return false;
    return true;
}

/// @brief Convert absolute cubics to relative motion with a bound on control subtraction.
/// @param a Primary trajectory or gap.
/// @param b Secondary trajectory or gap.
/// @param volume Screening sweep, absent for an uncovered profile.
/// @return Independent one-slab schedule input, preserving unavailable data.
inline schedule::Slab relative(const std::optional<Cubic>& a, const std::optional<Cubic>& b,
                               const std::optional<schedule::Sweep>& volume) {
    using namespace relative_roundoff;
    schedule::Slab result{{}, volume, (a && a->impulse_at_start) || (b && b->impulse_at_start)};
    if (!a || !b) return result;
    auto& motion = result.motion.emplace();
    if (!usable(*a) || !usable(*b)) return result; // Default bound is invalid, never exact.
    double loss = 0.;
    for (unsigned j = 0; j < 4; ++j) {
        double l1 = 0.;
        for (unsigned k = 0; k < 3; ++k) {
            const double x = a->control_m[j][k], y = b->control_m[j][k];
            const double delta = y - x;
            if (!std::isfinite(delta)) return result;
            motion.control_m[j][k] = delta;
            l1 = plus(l1, std::abs(residual(y, -x, delta)));
        }
        loss = std::max(loss, l1);
    }
    const auto& first = a->error;
    const auto& second = b->error;
    motion.error.position_m = plus(plus(first.position_m, second.position_m), loss);
    if ((first.derivative_m || first.position_m == 0.) &&
        (second.derivative_m || second.position_m == 0.)) {
        // Relative derivative controls are three times adjacent control differences.
        const double bound =
            plus(first.derivative_m.value_or(0.), second.derivative_m.value_or(0.));
        motion.error.derivative_m = plus(bound, times(6., loss));
    }
    return result;
}

} // namespace conjkit::index::detail
