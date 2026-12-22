/**
 * @file numerics.cpp
 * @brief Exercise the three-vector primitives shared by every domain.
 * @author Watson
 */
#include "core/numerics/vec3.hpp"
#include "reporting/check.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::numerics;

static_assert(noexcept(dot(Vec3{}, Vec3{})));
static_assert(noexcept(norm(Vec3{})));
static_assert(noexcept(cross(Vec3{}, Vec3{})));

/// Check that each product is fused, so no product is rounded before it is added.
void fused_products() {
    // (1 + 2^-30)^2 - 1 = 2^-29 + 2^-60. A separately rounded square loses the last term.
    const double x = 1. + 0x1p-30;
    CHECK(dot({x, 1., 0.}, {x, -1., 0.}) == 0x1p-29 + 0x1p-60);
    CHECK(dot({0., x, 1.}, {0., x, -1.}) == 0x1p-29 + 0x1p-60);
    CHECK(dot({1., 2., 3.}, {4., -5., 6.}) == 12.);
    CHECK(add({-1., 2., 3.}, x, {x, 0., 1.}) == Vec3{0x1p-29 + 0x1p-60, 2., 3. + x});
}

/// Check the length across the binary64 range and its exact scaling by powers of two.
void scaled_norm() {
    CHECK(norm({3., 4., 0.}) == 5.);
    CHECK(norm({0., 0., 0.}) == 0.);
    CHECK(norm({2., -3., 6.}) == 7.);
    // Squaring either vector directly would overflow or vanish.
    CHECK(norm({0x3p+600, 0x4p+600, 0.}) == 0x5p+600);
    CHECK(norm({0., 0x3p-600, -0x4p-600}) == 0x5p-600);
    CHECK(norm({std::numeric_limits<double>::infinity(), 1., 2.}) ==
          std::numeric_limits<double>::infinity());
    // A power of two changes only the exponent of every operand, so the rounded
    // significand of the length cannot depend on it.
    for (const Vec3 v : {Vec3{0.1, 0.7, -1.3}, Vec3{6871234.25, -1234567.875, 3.0e-3},
                         Vec3{7612.123456789, 1.0e-9, -0.333333333}}) {
        const double length = norm(v);
        CHECK(std::abs(length - std::hypot(v[0], v[1], v[2])) <=
              2 * std::numeric_limits<double>::epsilon() * length);
        for (int k : {-300, -52, -1, 1, 40, 300}) {
            const Vec3 scaled{std::scalbn(v[0], k), std::scalbn(v[1], k), std::scalbn(v[2], k)};
            CHECK(norm(scaled) == std::scalbn(length, k));
        }
    }
}

/// Check the length against the defining sequence of rounded operations at every exponent.
void defining_operations() {
    // The definition: scale by the power of two of the largest component, sum the squares
    // in a fixed order, take one root and scale back.
    const auto reference = [](const Vec3& v) {
        const double largest = std::max({std::abs(v[0]), std::abs(v[1]), std::abs(v[2])});
        if (largest == 0.) return 0.; // The logarithm of zero has no finite exponent.
        const int exponent = std::ilogb(largest);
        const double x = std::scalbn(v[0], -exponent);
        const double y = std::scalbn(v[1], -exponent);
        const double z = std::scalbn(v[2], -exponent);
        return std::scalbn(std::sqrt((x * x + y * y) + z * z), exponent);
    };
    // A fixed multiplicative congruential sequence keeps the cases identical everywhere.
    std::uint64_t state = 0x9e3779b97f4a7c15ull;
    const auto next = [&state] {
        state = state * 6364136223846793005ull + 1442695040888963407ull;
        return state >> 11;
    };
    unsigned mismatches = 0;
    for (int trial = 0; trial < 200000; ++trial) {
        Vec3 v{};
        // Cover the subnormal range, the largest finite exponent and widely separated axes.
        const int common = static_cast<int>(next() % 2098) - 1074;
        for (auto& component : v) {
            const double significand = 1. + static_cast<double>(next()) * 0x1p-53;
            const int spread = static_cast<int>(next() % 120) - 110;
            component = std::scalbn(next() % 2 ? significand : -significand,
                                    std::min(common + spread, 1023));
        }
        const double expected = reference(v), actual = norm(v);
        mismatches += !(actual == expected || (std::isinf(actual) && std::isinf(expected)));
    }
    CHECK(mismatches == 0);
    const double least = std::numeric_limits<double>::denorm_min();
    const double most = std::numeric_limits<double>::max();
    for (const Vec3 v : {Vec3{least, 0., 0.}, Vec3{least, least, -least}, Vec3{most, 0., 0.},
                         Vec3{most, most, most}, Vec3{0x1p-1022, 0x1p-1023, 0.},
                         Vec3{0x1p+1023, -0x1p+1022, 0x1p+1000}})
        CHECK(norm(v) == reference(v));
}

/// Check the orientation of the cross product and the remaining componentwise helpers.
void componentwise() {
    const Vec3 x{1., 0., 0.}, y{0., 1., 0.}, z{0., 0., 1.};
    CHECK(cross(x, y) == z && cross(y, z) == x && cross(z, x) == y);
    CHECK(cross(y, x) == Vec3{0., 0., -1.});
    CHECK(cross({1., 2., 3.}, {4., 5., 6.}) == Vec3{-3., 6., -3.});
    CHECK(difference({4., 5., 6.}, {1., 3., 7.}) == Vec3{3., 2., -1.});
    CHECK(finite({1., -2., 0.}));
    CHECK(!finite({1., std::numeric_limits<double>::infinity(), 0.}));
    CHECK(!finite({0., 0., std::numeric_limits<double>::quiet_NaN()}));
}
} // namespace

/// @brief Run the shared vector checks.
/// @return Zero if every check passes.
int main() {
    fused_products();
    scaled_norm();
    defining_operations();
    componentwise();
    return finish();
}
