/**
 * @file dispersion_bounds.hpp
 * @brief Bound split relative affine motion against inner and outer screening volumes.
 * @author Watson
 */
#pragma once

#include <conjkit/dispersion.hpp>

#include "../../core/relative_roundoff.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace conjkit::dispersion::detail {
using relative_roundoff::infinity;
using relative_roundoff::plus;
using relative_roundoff::residual;
using relative_roundoff::times;

/// @brief Scalar estimate and a nonnegative absolute error in the same units.
struct Bound {
    double value{}; ///< Rounded estimate.
    double error{}; ///< Inclusive bound on the absolute difference from the exact expression.

    /// @brief Check that the enclosure has representable components.
    /// @return True if both stored numbers are finite.
    bool valid() const noexcept { return std::isfinite(value) && std::isfinite(error); }
};

/// @brief Bound a scalar difference, including any error already present in its operands.
/// @param a Minuend.
/// @param b Subtrahend.
/// @return Difference and absolute residual bound.
inline Bound subtract(Bound a, Bound b) noexcept {
    const double value = a.value - b.value;
    const double loss = std::abs(residual(a.value, -b.value, value));
    return {value, plus(loss, plus(a.error, b.error))};
}

/// @brief Evaluate an affine displacement with bounded initial state and elapsed time.
/// @param x Starting coordinate in meters.
/// @param v Velocity in meters per second.
/// @param t Elapsed time in seconds.
/// @return Coordinate in meters with an absolute arithmetic error bound.
inline Bound drift(Bound x, Bound v, Bound t) noexcept {
    if (v.value == 0. && v.error == 0.) return x;
    const double value = std::fma(v.value, t.value, x.value);
    const double dv = times(v.error, plus(std::abs(t.value), t.error));
    const double dt = times(std::abs(v.value), t.error);
    double error = plus(x.error, plus(dv, dt));
    // A product of two binary64 numbers has at most 106 significant bits. Above
    // this threshold its low bit is representable even for the FMA residual.
    // Otherwise a rounded zero residual cannot prove exactness.
    const double product = v.value * t.value;
    if (t.value != 0. && v.value != 0. &&
        (std::abs(product) < 0x1p-968 || !std::isfinite(product) ||
         std::fma(v.value, t.value, -product) != 0. || residual(x.value, product, value) != 0.)) {
        const double magnitude = std::abs(value);
        error = plus(error, std::nextafter(magnitude, infinity) - magnitude);
    }
    return {value, error};
}

/// @brief Linear displacement estimate and uniform component error bounds.
struct Arc {
    CartesianState relative{}; ///< Secondary minus protected state at the split start.
    Vec3 errors{};             ///< Uniform component bounds over the full closed slab in meters.
    double lower_s{};          ///< Lower bound on elapsed duration.
    double upper_s{};          ///< Upper bound on elapsed duration.
    bool uncertain_velocity{}; ///< Whether a rounded zero relative velocity could hide motion.
};

/// @brief Rebase the relative source directly, applying any active impulse after subtraction.
/// @param a Original primary state.
/// @param b Original secondary state.
/// @param source Closed original interval in seconds.
/// @param interval Closed split slab in seconds.
/// @param burn Active impulse, null before ignition or for nominal motion.
/// @return Bounded linear arc or a range error when no finite enclosure is available.
inline std::expected<Arc, screen::Error> rebase(const CartesianState& a, const CartesianState& b,
                                                screen::Window source, screen::Window interval,
                                                const Path* burn) noexcept {
    const auto [left, right] = interval;
    const auto elapsed = subtract({left}, {source.begin_s});
    const auto duration = subtract({right}, {left});
    const auto age = burn ? subtract({left}, {burn->ignition_s}) : Bound{};
    Arc arc{};
    // The unsplit fleet uses its rounded edge difference. Include both that
    // endpoint and the exact elapsed time, even after a short final split.
    const auto source_error =
        right == source.end_s ? subtract({right}, {source.begin_s}).error : 0.;
    const auto time_error = plus(duration.error, source_error);
    arc.lower_s =
        time_error ? std::max(0., std::nextafter(duration.value - time_error, 0.)) : duration.value;
    arc.upper_s = plus(duration.value, time_error);
    if (!elapsed.valid() || !duration.valid() || !age.valid() || !std::isfinite(arc.upper_s))
        return std::unexpected(screen::Error::arithmetic_range);
    for (unsigned k = 0; k < 3; ++k) {
        auto v = subtract({b.velocity_mps[k]}, {a.velocity_mps[k]});
        auto x = drift(subtract({b.position_m[k]}, {a.position_m[k]}), v, elapsed);
        if (burn) {
            // Keep the high and low parts separate so a common velocity can cancel exactly.
            for (const auto delta : {burn->delta_v_mps[k], burn->delta_v_residual_mps[k]}) {
                x = drift(x, {-delta}, age);
                v = subtract(v, {delta});
            }
        }
        arc.relative.position_m[k] = x.value;
        arc.relative.velocity_mps[k] = v.value;
        arc.uncertain_velocity |= v.error != 0.;
        arc.errors[k] = plus(x.error, times(v.error, arc.upper_s));
        if (!x.valid() || !v.valid() || !std::isfinite(arc.errors[k]))
            return std::unexpected(screen::Error::arithmetic_range);
    }
    return arc;
}

/// @brief Convert a volume into its coordinate scales.
/// @param volume Validated fixed shape.
/// @return Half widths for a box or semi-axes for a sphere or ellipsoid.
inline Vec3 axes(const screen::Volume& volume) noexcept {
    if (const auto* box = std::get_if<screen::Box>(&volume)) return box->half_widths_m;
    if (const auto* ellipsoid = std::get_if<screen::Ellipsoid>(&volume))
        return ellipsoid->semi_axes_m;
    const auto radius = std::get<screen::Sphere>(volume).radius_m;
    return {radius, radius, radius};
}

/// @brief Check the tube against two concentric shapes using the existing linear kernel.
/// @param arc Bounded relative state and duration.
/// @param volume Validated nominal dimensions.
/// @return Certified classification with conservative time windows, or a retained fault.
inline std::expected<screen::LinearPass, screen::Error>
classify(const Arc& arc, const screen::Volume& volume) noexcept {
    if (arc.errors == Vec3{} && arc.lower_s == arc.upper_s)
        return screen::linear(arc.relative, arc.upper_s, volume);
    // In scaled coordinates the L1 error bounds both the L2 and infinity norms.
    // Thus an outer miss proves exclusion and an inner hit proves contact.
    const Vec3 scale = axes(volume);
    double margin = 0.;
    for (unsigned i = 0; i < 3; ++i)
        if (arc.errors[i] > 0.)
            margin = plus(margin, std::nextafter(arc.errors[i] / scale[i], infinity));
    const bool box = std::holds_alternative<screen::Box>(volume);
    auto shape = [box](const Vec3& sizes) -> screen::Volume {
        if (box) return screen::Box{sizes};
        return screen::Ellipsoid{sizes};
    };
    Vec3 outer = scale, inner = scale;
    bool usable = arc.lower_s > 0. && margin < 1.;
    if (margin > 0.) {
        for (unsigned i = 0; i < 3; ++i) {
            outer[i] = times(scale[i], plus(1., margin));
            if (!std::isfinite(outer[i])) return std::unexpected(screen::Error::arithmetic_range);
            if (usable) {
                inner[i] = std::nextafter(scale[i] * std::nextafter(1. - margin, 0.), 0.);
                usable = inner[i] > 0.;
            }
        }
    }
    auto pass = screen::linear(arc.relative, arc.upper_s, shape(outer));
    if (!pass || pass->contact == screen::Contact::outside) return pass;
    pass->contact = screen::Contact::unresolved;
    pass->closest_window = {0., arc.upper_s};
    if (arc.uncertain_velocity) pass->plateau = false;
    if (usable) {
        const auto check = screen::linear(arc.relative, arc.lower_s, shape(inner));
        if (!check) return std::unexpected(check.error());
        if (check->contact == screen::Contact::intersects)
            pass->contact = screen::Contact::intersects;
    }
    return pass;
}
} // namespace conjkit::dispersion::detail
