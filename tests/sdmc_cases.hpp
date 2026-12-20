/**
 * @file sdmc_cases.hpp
 * @brief Synthetic elliptic encounters whose minimum range follows from the triangle inequality.
 * @author Watson
 */
#pragma once

#include <conjkit/orbital_sampling.hpp>
#include <cmath>
#include <random>

/// @brief Deterministic orbit fixtures shared by the analytical and numerical simulation tests.
namespace conjkit::test {
/// @brief Ellipse and circle with exactly known separation at the ellipse's pericenter.
struct Encounter {
    orbital_sampling::Pair
        initial; ///< Starting Cartesian states at a random offset from pericenter.
    orbital_sampling::Window window; ///< Asymmetric observation interval containing pericenter.
    double minimum_m; ///< Difference of the two pericenter radii, attained at one aligned passage.
};

/// @brief Seeded sequence of prograde and retrograde passages with varying orbital curvature.
class Passes {
    std::mt19937_64 generator{
        217362190}; ///< Fixed standardized engine with no library distributions.
    /// @brief Extract one uniform binary64 coordinate from the upper 53 bits.
    /// @return Value from zero inclusive through one exclusive.
    double uniform() noexcept { return static_cast<double>(generator() >> 11) * 0x1p-53; }

  public:
    /// @brief Generate a finite-window encounter with an analytic minimum.
    /// @return Scenario or a propagation failure when shifting the epoch.
    std::optional<Encounter> next() noexcept {
        const double offset = .05 * uniform();
        const double radius = 1 + offset;
        const double tilt = (uniform() - .5) * 6.28;
        const double eccentricity = .3 * uniform();
        const double speed = std::sqrt((1 + eccentricity) / radius);
        const CartesianState a{{1., 0., 0.}, {0., 1., 0.}};
        const CartesianState b{{radius, 0., 0.},
                               {0., speed * std::cos(tilt), speed * std::sin(tilt)}};
        const double before = .01 + 4 * uniform();
        const double after = .01 + 4 * uniform();
        const double epoch = -3 * uniform();
        const auto primary = orbital_sampling::propagate(a, 1., epoch);
        const auto secondary = orbital_sampling::propagate(b, 1., epoch);
        if (!primary || !secondary) return {};
        // The primary remains at radius one. The secondary never comes inside
        // its pericenter radius. At time -epoch the two radius vectors align.
        return Encounter{
            {*primary, *secondary}, {1., -epoch - before, -epoch + after, .025, 0., 8192}, offset};
    }
};
} // namespace conjkit::test
