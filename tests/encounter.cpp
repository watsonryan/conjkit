/**
 * @file encounter.cpp
 * @brief Exercise independent state, frame and covariance projections.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/encounter.hpp>

#include <cmath>
#include <limits>
#include <utility>

using namespace conjkit;
using namespace conjkit::encounter;

namespace {
/// @brief Construct a diagonal covariance with known marginal variances.
/// @param x First variance.
/// @param y Second variance.
/// @param z Third variance.
/// @return Cartesian position covariance in square meters.
constexpr Covariance3 diagonal(double x, double y, double z) {
    return {{{x, 0, 0}, {0, y, 0}, {0, 0, z}}};
}

/// @brief Compare small synthetic fixture results at an absolute tolerance of 1e-11.
/// @param x Observed value.
/// @param y Expected value.
/// @return True if the absolute residual is below the test tolerance.
bool near(double x, double y) {
    return std::abs(x - y) < 1e-11;
}

/// @brief Verify rotated correlations, invalid matrices and degenerate RTN states.
void transforms() {
    // R=y, T=-x, N=z. xy and yz correlations rotate with the axes.
    const Object body{{{0, 7e6, 0}, {-7500, 0, 0}},
                      Instant{0},
                      Frame::eme2000,
                      Basis::rtn,
                      {{{4, 1, 2}, {1, 9, 3}, {2, 3, 16}}}};
    const auto c = inertial_covariance(body);
    CHECK(c && *c == Covariance3{{{9, -1, -3}, {-1, 4, 2}, {-3, 2, 16}}});
    Object invalid = body;
    invalid.state.velocity_mps = {0, 2, 0};
    CHECK(inertial_covariance(invalid) == std::unexpected(Error::undefined_rtn));
    invalid = body;
    invalid.covariance_m2[1][2] = 5;
    CHECK(inertial_covariance(invalid) == std::unexpected(Error::bad_covariance));
    invalid.covariance_m2 = diagonal(1, 0, 1);
    CHECK(inertial_covariance(invalid) == std::unexpected(Error::bad_covariance));
    invalid.covariance_m2 = diagonal(1, 1, -1);
    CHECK(inertial_covariance(invalid) == std::unexpected(Error::bad_covariance));
    invalid.covariance_m2 = diagonal(1, 1, 1);
    invalid.basis = static_cast<Basis>(99);
    CHECK(!inertial_covariance(invalid));
}

/// @brief Reject near-radial states before an unstable rotation changes an isotropic block.
void orientation() {
    Object body{{{4e6, 3e6, 5e6}, {4000, 3000.00000000008, 4999.99999999984}},
                Instant{0},
                Frame::eme2000,
                Basis::rtn,
                diagonal(1, 1, 1)};
    CHECK(inertial_covariance(body) == std::unexpected(Error::undefined_rtn));
    // With these axis-aligned inputs, the computed axes are mutually perpendicular
    // even when the angular momentum is too small to resolve the plane reliably.
    body.state = {{7e6, 0, 0}, {-7500, 1e-5, 0}};
    CHECK(inertial_covariance(body) == std::unexpected(Error::undefined_rtn));
    body.state.velocity_mps[1] = 1e-3;
    const auto resolved = inertial_covariance(body);
    CHECK(resolved && *resolved == body.covariance_m2);
    // A subnormal length can leave a nonunit radial axis even at a right angle.
    const double tiny = std::numeric_limits<double>::denorm_min();
    body.state = {{tiny, tiny, 0}, {0, 0, 1}};
    CHECK(inertial_covariance(body) == std::unexpected(Error::undefined_rtn));
    body.state = {{4e6, 3e6, 5e6}, {-3000, 4000, 10}};
    const auto inclined = inertial_covariance(body);
    CHECK(inclined);
    CHECK(inclined && *inclined == body.covariance_m2);
    if (inclined)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                CHECK(std::abs((*inclined)[i][j] - body.covariance_m2[i][j]) <=
                      64 * std::numeric_limits<double>::epsilon());
    // R = (3,4,0)/5. A single extra radial ULP contributes 12/25 of that ULP to XY.
    body.state = {{3e6, 4e6, 0}, {-4000., 3000., 0.}};
    body.covariance_m2[0][0] = std::nextafter(1., 2.);
    const auto perturbed = inertial_covariance(body);
    CHECK(perturbed && (*perturbed)[0][1] == (12. / 25.) * std::numeric_limits<double>::epsilon());
}

/// @brief Preserve a numerical error when a nonzero correlation rounds to zero.
void covariance_range() {
    Object a{{{7e6, 0, 0}, {0, 7500, 0}},
             Instant{0},
             Frame::gcrf,
             Basis::inertial,
             diagonal(16, 16, 16)};
    Object b = a;
    b.state.velocity_mps[2] = 25;
    const double tiny = std::numeric_limits<double>::denorm_min();
    CrossCovariance cross{};
    cross.primary_secondary_m2[1][0] = tiny;
    CHECK(prepare(a, b, cross, {1, 1}) == std::unexpected(Error::numerical_range));
    a.covariance_m2[0][1] = a.covariance_m2[1][0] = -tiny;
    CHECK(inertial_covariance(a) == std::unexpected(Error::numerical_range));

    // For the exact isotropic projection both variances would equal 2*tiny.
    // Products of the factor rows can underflow independently in this range.
    b.state.velocity_mps = {1, 7501, 1};
    a.covariance_m2 = b.covariance_m2 = diagonal(tiny, tiny, tiny);
    CHECK(prepare(a, b, Independent{}, {1, 1}) == std::unexpected(Error::numerical_range));
    const double low = std::numeric_limits<double>::min();
    a.covariance_m2 = b.covariance_m2 = diagonal(low, low, low);
    const auto resolved = prepare(a, b, Independent{}, {1, 1});
    CHECK(resolved && std::abs(resolved->plane.xx_m2 / (2 * low) - 1.) < 1.e-14);
    CHECK(resolved && std::abs(resolved->plane.yy_m2 / (2 * low) - 1.) < 1.e-14);
}

/// @brief Keep a failed relative covariance visible even when projection removes that axis.
void overflow_along_velocity() {
    const double maximum = std::numeric_limits<double>::max();
    Object a{{{7.e6, 0, 0}, {0, 7500, 0}},
             Instant{0},
             Frame::gcrf,
             Basis::inertial,
             diagonal(1., 1., maximum)};
    auto b = a;
    b.state.velocity_mps[2] = 1.;
    CHECK(prepare(a, b, Independent{}, {1, 1}) == std::unexpected(Error::numerical_range));
}
/// @brief Check timing, dependence assumptions, rejection and the zero-miss case.
void projection() {
    const Object a{{{7e6, 0, 0}, {0, 7500, 0}},
                   Instant{10},
                   Frame::eme2000,
                   Basis::inertial,
                   diagonal(4, 9, 16)};
    Object b{
        {{7e6 + 3, 4, 10}, {0, 7500, -5}}, a.epoch, a.frame, Basis::inertial, diagonal(1, 1, 1)};
    const Limits limits{1, 2};
    const Dependence omitted{};
    CHECK(std::holds_alternative<std::monostate>(omitted));
    CHECK(prepare(a, b, omitted, limits) == std::unexpected(Error::missing_dependence));
    const auto e = prepare(a, b, Independent{}, limits);
    CHECK(e && e->offset_s == 2 && e->speed_mps == 5 && e->miss_m == 5);
    CHECK(e && near(e->plane.xx_m2 + e->plane.yy_m2, 15));
    CHECK(e && near(e->plane.xx_m2 * e->plane.yy_m2 - e->plane.xy_m2 * e->plane.xy_m2, 50));
    const auto swap = prepare(b, a, Independent{}, limits);
    CHECK(swap && e && swap->miss_m == e->miss_m && swap->offset_s == e->offset_s);
    const auto correlated = prepare(a, b, CrossCovariance{diagonal(1, 1, 1)}, limits);
    CHECK(correlated && near(correlated->plane.xx_m2 + correlated->plane.yy_m2, 11));
    // The relative covariance alone is positive for this impossible joint distribution.
    CHECK(prepare(a, b, CrossCovariance{diagonal(-3, 0, 0)}, limits) ==
          std::unexpected(Error::bad_joint_covariance));
    CHECK(prepare(a, b, Independent{}, {1, 1}) == std::unexpected(Error::outside_window));
    CHECK(prepare(a, b, Independent{}, {6, 2}) == std::unexpected(Error::slow_encounter));
    CHECK(!prepare(a, b, Independent{}, {0, 2}));
    CHECK(!prepare(a, b, Independent{}, {1, -1}));
    b.epoch.tai_ns++;
    CHECK(prepare(a, b, Independent{}, limits) == std::unexpected(Error::epoch_mismatch));
    b.epoch = a.epoch;
    b.frame = Frame::gcrf;
    CHECK(prepare(a, b, Independent{}, limits) == std::unexpected(Error::frame_mismatch));
    b.frame = a.frame;
    b.state.position_m = a.state.position_m;
    const auto collision = prepare(a, b, Independent{}, limits);
    CHECK(collision && collision->miss_m == 0 && collision->offset_s == 0);
    b.state.velocity_mps = a.state.velocity_mps;
    CHECK(prepare(a, b, Independent{}, limits) == std::unexpected(Error::slow_encounter));
    b.state.velocity_mps[2] = std::numeric_limits<double>::quiet_NaN();
    CHECK(prepare(a, b, Independent{}, limits) == std::unexpected(Error::invalid_state));
}

/// @brief Exercise an inclusive speed threshold across very different power-of-two scales.
void speed_boundary() {
    const Object a{
        {{7e6, 0, 0}, {0, 0, 0}}, Instant{0}, Frame::gcrf, Basis::inertial, diagonal(1, 1, 1)};
    Object b = a;
    for (int exponent : {-700, 0, 700}) {
        // All three squares add exactly before the square root. Scaling by
        // the largest component instead can round this speed down one ULP.
        const double k = std::scalbn(1., exponent);
        const double expected = k * std::sqrt(131.);
        b.state.velocity_mps = {k, 3 * k, 11 * k};
        const auto result = prepare(a, b, Independent{}, {expected, 0});
        CHECK(result && result->speed_mps == expected);
        const double above = std::nextafter(expected, std::numeric_limits<double>::infinity());
        CHECK(prepare(a, b, Independent{}, {above, 0}) == std::unexpected(Error::slow_encounter));
    }
    // A rounded subnormal speed may give a nonunit velocity direction.
    const double tiny = std::numeric_limits<double>::denorm_min();
    b.state.velocity_mps = {tiny, tiny, 0};
    CHECK(prepare(a, b, Independent{}, {tiny, 0}) == std::unexpected(Error::numerical_range));
}

/// @brief Preserve exact perpendicularity and window checks at extreme binary scales.
void offset_boundary() {
    const Object a{
        {{0, 0, 0}, {0, 0, 0}}, Instant{0}, Frame::gcrf, Basis::inertial, diagonal(1, 1, 1)};
    auto b = a;
    const double tiny = std::numeric_limits<double>::denorm_min();
    for (int exponent : {-1074, -1000, 0, 1000}) {
        const double k = std::scalbn(1., exponent);
        b.state = {{k, 0, 0}, {k, 2 * k, 2 * k}};
        CHECK(prepare(a, b, Independent{}, {tiny, 0}) == std::unexpected(Error::outside_window));
        auto result = prepare(a, b, Independent{}, {tiny, 1});
        CHECK(result && result->offset_s == -1. / 9);
    }
    // A normalized velocity can move a mathematically zero offset off the boundary.
    for (int i = 1; i <= 9; ++i) {
        b.state = {{5., -3., 0.}, {3., 5., double(i)}};
        const auto result = prepare(a, b, Independent{}, {1., 0.});
        CHECK(result && result->offset_s == 0.);
    }
}

/// @brief Verify projected variance for an oblique velocity direction.
void oblique() {
    Object a{{{7e6, 0, 0}, {0, 1, 0}}, Instant{0}, Frame::gcrf, Basis::inertial, diagonal(1, 1, 1)};
    Object b{{{7e6 + 4, -3, 0}, {3, 5, 0}}, a.epoch, a.frame, Basis::inertial, diagonal(2, 3, 4)};
    auto e = prepare(a, b, Independent{}, {1, 1});
    CHECK(e && near(e->miss_m, 5) && near(e->offset_s, 0));
    CHECK(e && near(e->plane.xx_m2 + e->plane.yy_m2, 5 + 3 * 0.64 + 4 * 0.36));
}
} // namespace

/// @brief Run the encounter cases and return nonzero for any failure.
/// @return Zero on success, nonzero for invalid input or a failed check.
int main() {
    transforms();
    orientation();
    covariance_range();
    overflow_along_velocity();
    projection();
    speed_boundary();
    offset_boundary();
    oblique();
    return finish();
}
