/**
 * @file pc.cpp
 * @brief Exercise the disk and principal-square kernels against independent references.
 * @author Watson
 */
#include <conjkit/pc.hpp>
#include "reporting/check.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <type_traits>

namespace {
using namespace conjkit::pc;

/// Centered Gaussian with one square meter of variance along each axis.
constexpr Plane unit{{0, 0}, 1, 0, 1};
static_assert(noexcept(disk(unit, {1})));
// A bare number is not a radius, so it cannot be passed where one is expected.
static_assert(!std::is_invocable_v<decltype(&disk), Plane, double>);
static_assert(std::is_invocable_v<decltype(&disk), Plane, conjkit::HardBodyRadius>);
static_assert(noexcept(principal_square(unit, {1})));

/**
 * @brief Check an estimate against a specified relative tolerance.
 * @param result Kernel result to test.
 * @param expected Positive reference probability.
 * @param relative Allowed fractional discrepancy from the reference.
 */
void close(const std::expected<Estimate, Error>& result, double expected, double relative = 1e-12) {
    CHECK(result && std::abs(result->probability - expected) <= expected * relative);
    if (!result)
        std::fprintf(stderr, "  error %d, expected %.17g\n", int(result.error()), expected);
    else if (std::abs(result->probability - expected) > expected * relative)
        std::fprintf(stderr, "  got %.17g, expected %.17g\n", result->probability, expected);
}

/// Check analytic Gaussian masses and limiting cases.
void analytic() {
    // Rayleigh CDF and independent rectangular Gaussian mass.
    for (double r : {1e-11, 1e-5, 0.1, 1.0, 3.5, 6.0}) {
        const double side = std::erf(r / std::numbers::sqrt2);
        close(disk(unit, {r}), -std::expm1(-0.5 * r * r));
        close(principal_square(unit, {r}), side * side);
        close(principal_square({{0, 0}, 4, 0, 1}, {r}),
              side * std::erf(r / (2 * std::numbers::sqrt2)));
    }

    // A nearly repeated pair of eigenvalues must still have orthonormal axes,
    // including when the separation is subnormal.
    const double tiny = std::numeric_limits<double>::denorm_min();
    const auto isotropic = disk({{1, 0}, 1, 0, 1}, {1});
    const auto perturbed = disk({{1, 0}, 1, tiny, 1}, {1});
    CHECK(isotropic && perturbed &&
          std::abs(isotropic->probability - perturbed->probability) < 1e-14);

    // At R=1e-10 m the noncentral density varies negligibly over this square.
    close(principal_square({{1, 2}, 1, 0, 4}, {1e-10}), 1e-20 * std::exp(-1.) / std::numbers::pi);
}

/// Compare the disk estimates with independently integrated cases.
void disk_reference() {
    // Independent Cartesian density expansion and disk moments, see docs/pc.md.
    close(disk({{3, -1}, 4, 0.5, 1}, {1.5}), 0.09191080184716927415);
    close(disk({{0.7, 4}, 3, -1, 2}, {0.5}), 0.0002893240188522135485);
    close(disk({{4, 0}, 1, 0, 1}, {0.5}), 0.000062176091333292319);
    close(disk({{1, 1}, 1, 0, 1}, {1e-10}), 1.83939720585721161e-21);

    // Two means of order 100 km leave a minor coordinate near 16 m after
    // rotation. The Decimal series evaluates the exact binary64 inputs.
    constexpr double tiny_mass = 3.463224287532699e-14;
    close(disk({{96000., 72020.}, 640000003.24, 479999995.68, 360000005.76}, {2.}), tiny_mass);
    close(disk({{-72020., 96000.}, 360000005.76, -479999995.68, 640000003.24}, {2.}), tiny_mass);

    // Narrow-axis Gaussian tail and near-tangency with axis ratio 20,000.
    close(disk({{15, 0}, 1, 0, 4}, {1}), 1.0009340375343016e-45);
    close(disk({{0, 10.00725}, 1e4, 0, 2.5e-5}, {10}), 1.117447206225755e-4, 1e-10);
}

/// Check the two regions under rotation and consistent rescaling of lengths.
void region_and_invariance() {
    for (double angle : {0., 0.3, -0.9, 2.6}) {
        const double c = std::cos(angle), s = std::sin(angle);
        for (double scale : {1e-100, 1., 1e100}) {
            auto rotated = [&](double d) {
                return Plane{{scale * d * c, scale * d * s},
                             scale * scale * (900 + 61 * s * s),
                             scale * scale * (-61 * c * s),
                             scale * scale * (900 + 61 * c * c)};
            };
            const auto circle = disk(rotated(137), {scale * 30});
            const auto square = principal_square(rotated(137), {scale * 30});
            close(circle, 0.00007338327554738950646);
            close(square, 0.000120537243953910057);
            CHECK(circle && square && circle->probability < 1e-4 && square->probability > 1e-4);
            CHECK(circle && circle->evaluations > 0 && circle->evaluations <= 16376 &&
                  circle->refinement_delta >= 0.0);
            CHECK(square && square->evaluations == 0 && square->refinement_delta == 0.);
            close(disk(rotated(182), {scale * 30}), 7.36747452036011542e-8);
            close(principal_square(rotated(182), {scale * 30}), 1.34979303257258332e-7);
        }
    }
    const auto result = principal_square({{137, 0}, 900, 0, 961}, {30});
    CHECK(result && result->absolute_mean_m[0] == 0 && result->absolute_mean_m[1] == 137);
    CHECK(result && std::abs(result->sigma_m[0] - 31) < 1e-14 &&
          std::abs(result->sigma_m[1] - 30) < 1e-14);
    CHECK(result && std::abs(result->relative_eigengap - 61. / 961) < 1e-15);
}

/// Verify typed errors for invalid, ambiguous and unrepresentable cases.
void unusable_inputs() {
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    for (auto compute : {disk, principal_square}) {
        auto reject = [&](Plane plane, double radius, Error error) {
            auto result = compute(plane, {radius});
            CHECK(!result && result.error() == error);
        };
        for (double r : {-1., 0., nan, inf})
            reject(unit, r, Error::invalid_input);
        reject({{inf, 0}, 1, 0, 1}, 1, Error::invalid_input);
        reject({{0, 0}, 2, nan, 1}, 1, Error::invalid_input);
        reject({{0, 0}, -1, 0, 1}, 1, Error::not_positive_definite);
        reject({{0, 0}, 4, -2, 1}, 1, Error::not_positive_definite);
        reject({{0, 0}, 1, 1.01, 1}, 1, Error::not_positive_definite);
        reject({{0, 0}, 1, 0, 1e-12}, 1, Error::ill_conditioned);
        reject({{100, 0}, 1, 0, 2}, 1, Error::numerical_range);
        reject(unit, 1e-180, Error::underflow);
        if (compute == principal_square) reject(unit, 100, Error::saturation);
    }
    auto saturated = disk(unit, {100.});
    CHECK(saturated && saturated->probability == 1. && saturated->rounded_one);
    CHECK(saturated && saturated->log_complement == -5000.);
    for (auto plane : {Plane{{0., 0.}, 2., 0., 1.}, Plane{{.5, .5}, 1., 0., 1.}}) {
        auto q = disk(plane, {40.});
        CHECK(q ? q->probability > .99999999 && !q->rounded_one && !q->log_complement
                : q.error() == Error::saturation || q.error() == Error::numerical_range ||
                      q.error() == Error::no_convergence);
    }
    auto interior = disk(unit, {8.});
    CHECK(interior && interior->probability < 1. && !interior->rounded_one);
    for (double xy : {0., 1e-12}) {
        Plane displaced{{1, 1}, 1, xy, 1};
        auto result = principal_square(displaced, {1});
        CHECK(!result && result.error() == Error::ambiguous_axes);
        CHECK(disk(displaced, {1}));
    }
}
} // namespace

/**
 * @brief Run the projected probability regression suite.
 * @return Zero on success or one if a check failed.
 */
int main() {
    analytic();
    disk_reference();
    region_and_invariance();
    unusable_inputs();
    const Plane p{{3, 4}, 9, 2, 5};
    // A number is not a mode. Each rule has a name, and only a fixed rule has an order.
    static_assert(!std::is_convertible_v<int, PrincipalMode>);
    static_assert(PrincipalOptions{}.mode == PrincipalMode::fixed(64));
    static_assert(PrincipalMode::fixed(2).valid() && PrincipalMode::fixed(65536).valid() &&
                  !PrincipalMode::fixed(1).valid() && !PrincipalMode::fixed(65537).valid());
    static_assert(PrincipalMode::adaptive().valid() && PrincipalMode::adaptive().disk() &&
                  PrincipalMode::fixed(64).disk() && !PrincipalMode::equal_area_square().disk() &&
                  !PrincipalMode::circumscribed_square().disk());
    static_assert(!PrincipalMode{PrincipalRule::adaptive_disk, 7}.valid());
    // CARA writes the same choice as one integer: -1, 0, 1 or the fixed order.
    for (int cara : {-1, 0, 1, 2, 64, 65536}) {
        const auto mode = PrincipalMode::from_cara(cara);
        CHECK(mode && mode->valid() && mode->cara() == cara);
    }
    CHECK(PrincipalMode::from_cara(-1) == PrincipalMode::circumscribed_square() &&
          PrincipalMode::from_cara(0) == PrincipalMode::equal_area_square() &&
          PrincipalMode::from_cara(1) == PrincipalMode::adaptive() &&
          PrincipalMode::from_cara(64) == PrincipalMode::fixed(64));
    CHECK(!PrincipalMode::from_cara(-2) && !PrincipalMode::from_cara(65537));
    auto gc = principal_circle(p, {1.});
    CHECK(gc && !gc->fallback && gc->requested_mode == PrincipalMode::fixed(64) &&
          gc->effective_mode == PrincipalMode::fixed(64) &&
          std::abs(gc->estimate.probability / 0.014361792038162296 - 1) < 1e-13);
    auto low = principal_circle(p, {1.}, {.mode = PrincipalMode::fixed(2)});
    CHECK(low && low->fallback && low->requested_mode == PrincipalMode::fixed(2) &&
          low->effective_mode == PrincipalMode::adaptive());
    CHECK(
        !principal_circle(p, {1.}, {.mode = PrincipalMode::fixed(2), .adaptive_fallback = false}));
    CHECK(!principal_circle(p, {1.}, {.mode = PrincipalMode::fixed(1)}));
    CHECK(!principal_circle(p, {1.}, {.mode = {PrincipalRule::adaptive_disk, 7}}));
    auto circ = principal_circle(p, {1.}, {.mode = PrincipalMode::circumscribed_square()});
    auto equal = principal_circle(p, {1.}, {.mode = PrincipalMode::equal_area_square()});
    CHECK(circ && equal && circ->estimate.probability > equal->estimate.probability);
    CHECK(circ->effective_mode == PrincipalMode::circumscribed_square() &&
          equal->effective_mode == PrincipalMode::equal_area_square());
    auto corrected = principal_circle({{0, 0}, 1, 1, 1}, {1.}, {.minimum_variance_m2 = .001});
    CHECK(corrected && corrected->covariance.remediated &&
          !corrected->covariance.positive_definite);
    auto invalid = condition({{0, 0}, 1, 2, 1}, 0.);
    CHECK(!invalid && invalid.error() == Error::not_positive_definite);
    auto both = condition({{0, 0}, -1, 0, -1}, .25);
    CHECK(both && both->plane.xx_m2 == .25 && both->plane.yy_m2 == .25 && both->plane.xy_m2 == 0.);
    auto tiny = condition({{0, 0}, 1, 0, 1e-7}, 1e-5);
    CHECK(tiny && tiny->positive_definite && tiny->remediated && tiny->plane.yy_m2 == 1e-5);
    // Unit major variance and a 1e-4 m standard deviation after clipping.
    const double reference = std::erf(1. / std::numbers::sqrt2) -
                             1.e-8 * std::exp(-.5) / std::sqrt(2. * std::numbers::pi);
    for (const auto& plane :
         {Plane{{}, 1., 0., 0.}, Plane{{}, .5, .5, .5}, Plane{{}, 1., 0., 1.e-12}}) {
        const auto clipped = principal_circle(plane, {1.});
        CHECK(clipped && clipped->covariance.audit.remediated &&
              clipped->covariance.audit.adjusted_variances_m2 == std::array{1., 1.e-8} &&
              std::abs(clipped->estimate.probability - reference) < 1.e-12);
        CHECK(!principal_circle(plane, {1.}, {.covariance_policy = CovariancePolicy::strict}));
    }
    CHECK(principal_circle({{}, 0., 0., -1.}, {1.}) ==
          std::unexpected(Error::not_positive_definite));
    CHECK(!principal_circle(
        unit, {1.}, {.minimum_variance_m2 = .5, .covariance_policy = CovariancePolicy::strict}));
    return finish();
}
