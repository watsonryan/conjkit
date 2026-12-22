/**
 * @file diagnostics.cpp
 * @brief Check projected ellipse geometry, covariance conditioning and undefined directions.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/diagnostics.hpp>
#include <cmath>
#include <numbers>

/// @brief Verify closed-form eigenvalues and coordinate transformations for a rotated ellipse.
/// @return Failure count status.
int main() {
    using namespace conjkit;
    using namespace encounter;
    const Covariance3 c{{{2.5, 2., 0.}, {2., 2.5, 0.}, {0., 0., 2.}}};
    Object a{{{7000000., 0., 0.}, {0., 2., 0.}}, Instant{0}, Frame::eme2000, Basis::inertial, c};
    Object b = a;
    b.state.position_m[0] += 4.;
    b.state.velocity_mps[2] = 3.;
    const auto run = [&] { return diagnostics::circle(a, b, Independent{}, {.1, 1.}, {1.}); };
    auto info = run();
    CHECK(info);
    if (!info) return finish();
    CHECK(info->geometry.miss_m == 4.);
    CHECK(info->radius_m == 1.);
    CHECK(info->clock_deg && std::abs(*info->clock_deg - 45.) < 1.e-12);
    CHECK(info->miss_sigma_m && std::abs(*info->miss_sigma_m - 3. / std::sqrt(5.)) < 1.e-13);
    CHECK(info->phase_deg &&
          std::abs(*info->phase_deg - std::atan2(3., 2.) * 180. / std::numbers::pi) < 1.e-12);
    CHECK(std::abs(info->principal.estimate.sigma_m[0] - 3.) < 1.e-13);
    CHECK(std::abs(info->principal.estimate.sigma_m[1] - 1.) < 1.e-13);
    CHECK(std::abs(info->primary_condition - 9.) < 1.e-12);
    CHECK(std::abs(info->secondary_condition - 9.) < 1.e-12);
    CHECK(std::abs(info->combined_condition - 9.) < 1.e-12);
    CHECK(std::abs(info->projected_condition - 9.) < 1.e-12);
    for (unsigned j = 0; j < 3; ++j)
        CHECK(std::abs(info->rtn_sigma_m[j] - std::sqrt(2. * c[j][j])) < 1.e-13);
    const auto cross = CrossCovariance{{{{.25, 0., 0.}, {0., .25, 0.}, {0., 0., .25}}}};
    const auto dependent = diagnostics::circle(a, b, cross, {.1, 1.}, {1.});
    CHECK(dependent && std::abs(dependent->combined_condition - 17.) < 1.e-12);
    CHECK(dependent && std::abs(dependent->rtn_sigma_m[0] - std::sqrt(4.5)) < 1.e-13);
    // An exact zero transverse variance survives as a zero RTN sigma. Only
    // the integrated plane uses a variance floor. A singular matrix has infinite condition.
    auto first = a, second = b;
    first.covariance_m2 = second.covariance_m2 = {{{.5, 0., 0.}, {}, {0., 0., 1.}}};
    const auto clipped = diagnostics::circle(first, second, Independent{}, {.1, 1.}, {1.});
    CHECK(clipped && clipped->principal.covariance.audit.remediated &&
          clipped->principal.estimate.sigma_m[1] == 1.e-4 && clipped->rtn_sigma_m[1] == 0.);
    CHECK(clipped && std::isinf(clipped->primary_condition) &&
          std::isinf(clipped->secondary_condition) && std::isinf(clipped->combined_condition) &&
          std::isinf(clipped->projected_condition));
    CHECK(!diagnostics::circle(first, second, Independent{}, {.1, 1.}, {1.},
                               {.covariance_policy = pc::CovariancePolicy::strict}));
    a.basis = Basis::rtn;
    b.state.position_m[0] -= 4.;
    info = run();
    CHECK(info && !info->clock_deg && !info->miss_sigma_m);
    b.state.position_m[0] += 4.;
    a.covariance_m2[0][1] = a.covariance_m2[1][0] = 0.;
    b.covariance_m2 = a.covariance_m2;
    info = run();
    CHECK(info && !info->clock_deg && info->miss_sigma_m &&
          std::abs(*info->miss_sigma_m - std::sqrt(5.)) < 1.e-12);
    b.state.velocity_mps = {};
    info = run();
    CHECK(info && !info->phase_deg);
    CHECK(!diagnostics::circle(a, b, Independent{}, {.1, 1.}, {0.}));
    b.covariance_m2[2][2] = -1;
    CHECK(!run());
    return finish();
}
