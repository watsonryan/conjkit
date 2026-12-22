/**
 * @file foster.cpp
 * @brief Verify miss-aligned Gaussian disk and square probabilities and numerical failures.
 * @author Watson
 */
#include <conjkit/foster.hpp>
#include <conjkit/pc.hpp>
#include "reporting/check.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <utility>

namespace {
using namespace conjkit::pc;
using enum FosterRegion;

/// @brief Centered one-meter standard deviation Gaussian.
constexpr Plane unit{{0., 0.}, 1., 0., 1.};
/// @brief Offset with correlated errors and a nontrivial miss axis.
constexpr Plane correlated{{3., -1.}, 4., .5, 1.};

static_assert(noexcept(foster(unit, {1.})));

/**
 * @brief Compare a successful estimate to a reference and verify method diagnostics.
 * @param plane Bivariate Gaussian in SI units.
 * @param radius Collision radius in meters.
 * @param options Explicit Foster region and work settings.
 * @param expected Reference probability.
 * @param tolerance Allowed relative difference.
 */
void check_mass(Plane plane, double radius, FosterOptions options, double expected,
                double tolerance = 2e-12) {
    const auto result = foster(plane, {radius}, options);
    CHECK(result && std::abs(result->probability - expected) <= expected * tolerance);
    CHECK(result && result->region == options.region && result->evaluations > 0 &&
          result->evaluations <= 5 * (16u * (1u << options.max_refinements) + 1) &&
          result->refinement_delta >= 0.);
    if (result && std::abs(result->probability - expected) > expected * tolerance)
        std::fprintf(stderr, "actual %.17g, expected %.17g\n", result->probability, expected);
    if (!result)
        std::fprintf(stderr, "Foster error %d, expected %.17g\n", int(result.error()), expected);
}

/** @brief Test the Rayleigh CDF and independent normal products under all three regions. */
void analytic() {
    for (double r : {1e-10, 1e-4, .1, 1., 3., 6.}) {
        check_mass(unit, r, {circle}, -std::expm1(-.5 * r * r));
        for (auto region : {square, equal_area_square}) {
            const double w = region == square ? r : r * std::sqrt(std::numbers::pi) / 2;
            const auto p = std::erf(w / std::numbers::sqrt2);
            check_mass(unit, r, {region, ZeroMiss::plane_axes}, p * p);
            const auto result = foster(unit, {r}, {region, ZeroMiss::plane_axes});
            CHECK(result && std::abs(result->half_width_m - w) <= 1e-15 * w);
        }
    }
    for (double miss : {.01, .5, 2., 5.}) {
        const Plane plane{{0., -miss}, 4., 0., 1.};
        for (auto region : {square, equal_area_square}) {
            const double w = region == square ? 1. : std::sqrt(std::numbers::pi) / 2;
            const auto px = .5 * (std::erfc((miss - w) / std::numbers::sqrt2) -
                                  std::erfc((miss + w) / std::numbers::sqrt2));
            const auto py = std::erf(w / (2 * std::numbers::sqrt2));
            check_mass(plane, 1., {region}, px * py);
        }
    }
}

/** @brief Check correlated cases against independent Cartesian series integrations. */
void references() {
    check_mass(correlated, 1.5, {circle}, .09191080184716927415);
    check_mass(correlated, 1.5, {square}, .11946001190614038457);
    check_mass(correlated, 1.5, {equal_area_square}, .09096331043967189352);
    constexpr Plane zero{{0., 0.}, 2., 1., 4.};
    check_mass(zero, 1., {square, ZeroMiss::plane_axes}, .20973190461165782581);
    check_mass(zero, 1., {equal_area_square, ZeroMiss::plane_axes}, .16950004417009173113);
    const auto centered = foster(zero, {1.});
    const auto disk_mass = disk(zero, {1.});
    CHECK(centered && centered->miss_axis[0] == 1. && centered->miss_axis[1] == 0.);
    CHECK(centered && disk_mass &&
          std::abs(centered->probability - disk_mass->probability) < 1e-13);
    check_mass(correlated, 1.5, {square, ZeroMiss::plane_axes}, .11946001190614038457);
    const auto result = foster(correlated, {1.5});
    CHECK(result && std::abs(result->miss_m - std::sqrt(10.)) < 1e-15);
    CHECK(result && std::abs(result->miss_axis[0] - 3 / std::sqrt(10.)) < 1e-15);
    CHECK(result && std::abs(result->miss_axis[1] + 1 / std::sqrt(10.)) < 1e-15);
    CHECK(result && std::abs(result->sigma_x_m - std::sqrt(3.4)) < 1e-15);
    CHECK(result && std::abs(result->conditional_sigma_m - std::sqrt(3.75 / 3.4)) < 1e-15);
    CHECK(result && std::abs(result->conditional_slope - 1.3 / 3.4) < 1e-15);
    const auto principal = principal_square(correlated, {1.5});
    CHECK(principal && std::abs(principal->probability - .11946001190614038457) > 1e-4);
}

/** @brief Check disk agreement for narrow chords, remote tails and anisotropic encounters. */
void compare_disks() {
    for (const auto& [plane, r] : std::array{std::pair{Plane{{.7, 4.}, 3., -1., 2.}, .5},
                                             std::pair{Plane{{1., 1.}, 1., 0., 1.}, 1e-10},
                                             std::pair{Plane{{15., 0.}, 1., 0., 4.}, 1.},
                                             std::pair{Plane{{0., 10.00725}, 1e4, 0., 2.5e-5}, 10.},
                                             std::pair{Plane{{137., 0.}, 900., 0., 961.}, 30.},
                                             std::pair{Plane{{182., 0.}, 900., 0., 961.}, 30.},
                                             std::pair{Plane{{1., 0.}, 1., .999999, 1.}, 1.}}) {
        const auto reference = disk(plane, {r});
        CHECK(reference);
        if (reference) check_mass(plane, r, {circle}, reference->probability, 1e-10);
    }
}

/** @brief Rotate and rescale both covariance and mean without changing the mass. */
void invariants() {
    for (double theta : {.2, 1.3, -2.2}) {
        const double c = std::cos(theta), s = std::sin(theta);
        for (double a : {1e-100, 1., 1e100}) {
            const Plane rotated{{a * (3 * c + s), a * (3 * s - c)},
                                a * a * (4 * c * c - c * s + s * s),
                                a * a * (3 * c * s + .5 * (c * c - s * s)),
                                a * a * (4 * s * s + c * s + c * c)};
            check_mass(rotated, 1.5 * a, {circle}, .09191080184716927415);
            check_mass(rotated, 1.5 * a, {square}, .11946001190614038457);
            check_mass(rotated, 1.5 * a, {equal_area_square}, .09096331043967189352);
        }
    }
}

/**
 * @brief Require explicit failure instead of a fabricated estimate.
 * @param plane Input plane.
 * @param radius Radius in meters.
 * @param options Region and budget.
 * @param reason Expected error code.
 */
void reject(Plane plane, double radius, FosterOptions options, FosterError reason) {
    const auto result = foster(plane, {radius}, options);
    CHECK(!result && result.error() == reason);
}

/** @brief Reject unusable geometry and an insufficient refinement budget. */
void errors() {
    for (auto region : {square, equal_area_square}) {
        reject(unit, 1., {region}, FosterError::undefined_axis);
        reject({{0., 0.}, 2., 1., 4.}, 1., {region}, FosterError::undefined_axis);
    }
    for (double r : {0., -1., std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::quiet_NaN()})
        reject(unit, r, {}, FosterError::invalid_input);
    reject(unit, 1., {static_cast<FosterRegion>(255)}, FosterError::invalid_input);
    reject(unit, 1., {circle, static_cast<ZeroMiss>(255)}, FosterError::invalid_input);
    reject(unit, 1., {circle, ZeroMiss::plane_axes, 0}, FosterError::invalid_input);
    reject(unit, 1., {circle, ZeroMiss::plane_axes, 999}, FosterError::invalid_input);
    reject(correlated, 1., {circle, ZeroMiss::plane_axes, 1}, FosterError::no_convergence);
    const FosterOptions strict{.covariance_policy = CovariancePolicy::strict};
    reject({{1., 0.}, 1., 1., 1.}, 1., strict, FosterError::covariance);
    reject({{1., 0.}, -1., 0., 2.}, 1., strict, FosterError::covariance);
    reject({{1., 0.}, 2., 3., 1.}, 1., strict, FosterError::covariance);
    reject({{1., 0.}, 1., 0., 1e-12}, 1., strict, FosterError::covariance);
    reject({{0., std::numeric_limits<double>::infinity()}, 1., 0., 1.}, 1., {},
           FosterError::invalid_input);
    reject(unit, 1e-180, {}, FosterError::numerical_range);
    reject(unit, 1e5, {}, FosterError::numerical_range);
    reject(unit, 100., {}, FosterError::numerical_range);
    reject({{50., 0.}, 1., .9, 1.}, 1., {}, FosterError::numerical_range);
}
} // namespace

/**
 * @brief Exercise the independent Foster quadrature.
 * @return Nonzero if any assertion fails.
 */
int main() {
    analytic();
    references();
    compare_disks();
    invariants();
    errors();
    auto area = foster(unit, {1.}, {.relative_tolerance = 1e-13});
    CHECK(area && area->integral_m2 &&
          std::abs(*area->integral_m2 + 2 * std::numbers::pi * std::expm1(-.5)) < 1e-13);
    auto clipped = foster({{0, 0}, 1, 1, 1}, {1.}, {.minimum_variance_m2 = .01});
    CHECK(clipped && clipped->remediated && !clipped->positive_definite);
    // A unit longitudinal Gaussian and transverse variance 1e-8 m². The
    // first-order correction to the line mass has a remainder below 1e-15.
    const double limit = std::erf(1. / std::numbers::sqrt2) -
                         1.e-8 * std::exp(-.5) / std::sqrt(2. * std::numbers::pi);
    for (const auto& plane :
         {Plane{{}, 1., 0., 0.}, Plane{{}, .5, .5, .5}, Plane{{}, 1., 0., 1.e-12}}) {
        const auto repair = foster(plane, {1.});
        CHECK(repair && repair->audit.remediated && repair->audit.floor_m2 == 1.e-8 &&
              repair->audit.adjusted_variances_m2 == std::array{1., 1.e-8} &&
              std::abs(repair->probability - limit) < 1.e-12);
    }
    CHECK(!foster(unit, {1.},
                  {.minimum_variance_m2 = .5, .covariance_policy = CovariancePolicy::strict}));
    CHECK(!foster(unit, {1.}, {.relative_tolerance = 0.}));
    CHECK(!foster(unit, {1.}, {.minimum_variance_m2 = -1.}));
    return finish();
}
