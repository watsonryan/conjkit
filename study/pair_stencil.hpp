/**
 * @file pair_stencil.hpp
 * @brief Evaluate the same original state polynomials for pair screening and trajectory reports.
 * @author Watson
 */
#pragma once
#include <conjkit/trajectory.hpp>
#include "core/numerics/compensated.hpp"
#include "core/numerics/vec3.hpp"

#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <string_view>

/// @brief Shared numerical helpers for trajectory diagnostics and local minimum refinement.
namespace conjkit::pair_screen::detail {
using numerics::Row;
using numerics::Wide;

using conjkit::delta_ns;

/// @brief Measure a compensated vector by its leading parts.
/// @param x Three components with their low-order parts.
/// @return Length of the rounded vector, in the units of its components.
inline double length(const Row<3>& x) noexcept {
    return numerics::norm({x[0].hi, x[1].hi, x[2].hi});
}

/// @brief Count TAI nanoseconds without signed overflow across the origin.
/// @param first Earlier instant.
/// @param last Later instant.
/// @return Nonnegative duration in integer nanoseconds.
inline std::uint64_t elapsed(Instant first, Instant last) {
    return ns_between(first, last);
}

/// @brief Retain interpolation residuals until the subtraction of geocentric states.
struct State {
    Row<3> position{}; ///< Position in the common inertial frame, in meters.
    Row<3> velocity{}; ///< Derivative of the selected interpolant, in meters per second.
};

/// @brief Evaluate the original source stencil to avoid differentiating rounded short subarcs.
/// @param arc Normalized arc supporting the query.
/// @param origin An integer epoch near the query time.
/// @param offset_ns Signed fractional nanoseconds from that origin.
/// @return Inertial state on the source chord or Hermite cubic.
inline State sample(const trajectory::Arc& arc, Instant origin, double offset_ns) {
    const auto& stencil = arc.state;
    const Wide ns = static_cast<double>(elapsed(stencil.begin, stencil.end));
    const auto time = Wide{delta_ns(stencil.begin, origin)} + offset_ns;
    const auto u = time / ns;
    const auto seconds = time / 1.e9;
    const auto dt = ns / 1.e9;
    const auto& [p, q] = stencil.samples;
    State value;
    for (unsigned k = 0; k < 3; ++k) {
        const Wide x = p.position_m[k], dx = Wide{q.position_m[k]} - x;
        if (arc.profile == trajectory::Profile::linear) {
            value.position[k] = x + u * dx;
            value.velocity[k] = dx / dt;
            continue;
        }
        if (offset_ns == delta_ns(origin, stencil.end)) {
            value.position[k] = q.position_m[k];
            value.velocity[k] = q.velocity_mps[k];
            continue;
        }
        const Wide a = p.velocity_mps[k], b = q.velocity_mps[k];
        const auto c = 3. * dx - dt * (2. * a + b), d = dt * (a + b) - 2. * dx;
        value.position[k] = x + seconds * a + u * u * (c + u * d);
        value.velocity[k] = a + u * (2. * c + 3. * u * d) / dt;
    }
    return value;
}

/// @brief Resolve secondary minus primary along primary radial, transverse and normal axes.
/// @param primary Reference state on the nominal path.
/// @param delta Relative position in meters.
/// @return RTN displacement, absent for undefined or poorly conditioned axes.
inline std::optional<Vec3> rtn(const State& primary, Vec3 delta) {
    const auto r = length(primary.position), v = length(primary.velocity);
    if (!std::isnormal(r) || !std::isnormal(v)) return {};
    const auto radial = normalized(primary.position, r);
    const auto h = perpendicular(radial, normalized(primary.velocity, v));
    if (!(inner(h, h).hi > std::numeric_limits<double>::epsilon())) return {};
    const auto normal = normalized(h);
    const Row<3> d{delta[0], delta[1], delta[2]};
    return Vec3{inner(d, radial).hi, inner(d, perpendicular(normal, radial)).hi,
                inner(d, normal).hi};
}
} // namespace conjkit::pair_screen::detail
