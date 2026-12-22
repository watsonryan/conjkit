/**
 * @file elrod.cpp
 * @brief Exercise the paired disk rule, moment references and covariance policy.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/elrod.hpp>
#include <cmath>
#include <limits>
#include <numbers>

/// @brief Compare against independent Cartesian moment series and exact Gaussian cases.
/// @return Nonzero on any regression.
int main() {
    using namespace conjkit::pc;
    const Plane p{{3, 4}, 9, 2, 5};
    const auto e = elrod(p, {1.});
    CHECK(e && e->order == 64 && e->evaluations == 96 && e->positive_definite && !e->remediated);
    CHECK(e && std::abs(e->probability / 0.014361792038162296 - 1) < 1e-13);
    const auto rotated = elrod({{4, -3}, 5, -2, 9}, {1.}, {.order = 15});
    CHECK(rotated && rotated->order >= 16 &&
          std::abs(rotated->probability / 0.014361792038162296 - 1) < 1e-13);
    CHECK(rotated && rotated->requested_order == 15);
    if (e) {
        const auto [a, b, c] = e->reverse_cholesky_m;
        CHECK(std::abs(a * a + b * b - 8.36) < 1e-13 && std::abs(c * c - 5.64) < 1e-13);
        CHECK(std::abs(b * c + 2.48) < 1e-13);
    }
    const auto tail = elrod({{10, 0}, 1, 0, 1}, {.01});
    CHECK(tail && std::abs(tail->probability / 9.6555674584854104e-27 - 1) < 1e-12);
    const auto far = elrod({{50., 0.}, 1., 0., 1.}, {.1});
    CHECK(!far && far.error() == Error::underflow);
    const auto central = elrod({{0, 0}, 1, 0, 1}, {1.});
    CHECK(central && std::abs(central->probability + std::expm1(-.5)) < 1e-15);
    const auto singular = Plane{{0, 0}, 1, 1, 1};
    CHECK(elrod(singular, {1.}, {.covariance_policy = CovariancePolicy::strict}) ==
          std::unexpected(Error::not_positive_definite));
    // First-order expansion in transverse variance for a unit disk. The
    // omitted terms contribute less than 1e-15 for major variances 1 and 2.
    const auto line = [](double variance) {
        return std::erf(1. / std::sqrt(2. * variance)) -
               1.e-8 * std::exp(-.5 / variance) / std::sqrt(2. * std::numbers::pi * variance);
    };
    const auto automatic = elrod(singular, {1.});
    CHECK(automatic && automatic->audit.remediated && automatic->audit.floor_m2 == 1.e-8 &&
          automatic->audit.original_variances_m2 == std::array{2., 0.} &&
          std::abs(automatic->probability - line(2.)) < 1.e-12);
    const auto narrow_positive =
        condition({{}, 1., 0., 1.e-12}, {1.}, Conditioning::elrod, CovariancePolicy::cara);
    CHECK(narrow_positive && !narrow_positive->remediated && narrow_positive->audit.floor_m2 == 0.);
    const auto diagonal = elrod({{}, 1., 0., 0.}, {1.});
    CHECK(diagonal && diagonal->audit.remediated &&
          std::abs(diagonal->probability - line(1.)) < 1.e-12);
    auto fixed = elrod(singular, {1.}, {.max_order = 65536, .minimum_variance_m2 = 1e-3});
    CHECK(fixed && !fixed->positive_definite && fixed->remediated);
    CHECK(fixed && std::abs(fixed->conditioned.xy_m2 - .9995) < 1e-15);
    if (fixed) {
        auto reference = disk(fixed->conditioned, {1.});
        CHECK(reference && std::abs(fixed->probability / reference->probability - 1) < 1e-12);
    }
    CHECK(elrod(p, {0.}) == std::unexpected(Error::invalid_input));
    CHECK(elrod(p, {1.}, {.order = 0}) == std::unexpected(Error::invalid_input));
    CHECK(elrod(p, {1.}, {.max_order = 65537}) == std::unexpected(Error::invalid_input));
    CHECK(elrod(p, {1.}, {.minimum_variance_m2 = -1.}) == std::unexpected(Error::invalid_input));
    CHECK(elrod(p, {1.}, {.order = 4, .max_order = 4}) == std::unexpected(Error::no_convergence));
    CHECK(!elrod({{0, 0}, 1, std::numeric_limits<double>::quiet_NaN(), 2}, {1.}));
    CHECK(!elrod({{0, 0}, 1, 0, 1e-8}, {1.}, {.max_order = 128}));
    auto narrow = elrod({{0, 0}, 1, 0, 1e-4}, {1.});
    CHECK(narrow && narrow->order > 64 && narrow->refinement_delta < 1e-12);
    return finish();
}
