/**
 * @file probability.cpp
 * @brief Check local disk units, analytic mass, joint covariance and failure context.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/probability.hpp>

#include <cmath>
#include <type_traits>

/// @brief Two simultaneous tracks meet with unit relative variance in the encounter plane.
/// @return Nonzero on an unexpected probability, projection or diagnostic.
int main() {
    using namespace conjkit;
    using namespace std::chrono_literals;
    static_assert(!std::is_convertible_v<double, HardBodyRadius>);
    static_assert(!std::is_convertible_v<MissMeters, HardBodyRadius>);
    constexpr auto cov = Covariance3{{{.5, 0, 0}, {0, .5, 0}, {0, 0, .5}}};
    constexpr encounter::Object a{.state = {{7.e6, 0, 0}, {0, 7500, 0}},
                                  .epoch = {27},
                                  .frame = encounter::Frame::gcrf,
                                  .basis = encounter::Basis::inertial,
                                  .covariance_m2 = cov};
    auto b = a;
    b.state.velocity_mps[0] = 100.;
    constexpr probability::Limits limits{.minimum_speed = {1.}, .maximum_offset = 1s};
    const auto run = [&](encounter::Dependence model = encounter::Independent{},
                         HardBodyRadius radius = {1.}) {
        return probability::disk(a, b, radius, model, limits);
    };
    const auto baseline = run();
    CHECK(baseline && baseline->geometry.speed_mps == 100.);
    CHECK(baseline && std::abs(baseline->probability().value + std::expm1(-.5)) < 1.e-15);
    auto cross = cov;
    for (int i = 0; i < 3; ++i)
        cross[i][i] *= .5;
    const auto paired = run(encounter::CrossCovariance{cross});
    CHECK(paired && std::abs(paired->probability().value + std::expm1(-1.)) < 1.e-15);
    const auto radius = run(encounter::Independent{}, {-1.});
    CHECK(!radius && radius.error().name() == "pc.invalid_input");
    const auto missing = run({});
    CHECK(!missing && missing.error().name() == "encounter.missing_dependence");
    b.epoch = {28};
    const auto epoch = run();
    CHECK(!epoch && epoch.error().name() == "encounter.epoch_mismatch" &&
          epoch.error().secondary_epoch.tai_ns == 28 && epoch.error().primary_epoch == a.epoch);
    b.epoch = a.epoch;
    b.covariance_m2[1][1] = -1.;
    const auto bad = run();
    CHECK(!bad && bad.error().input == probability::Input::secondary &&
          bad.error().name() == "encounter.bad_covariance");
    return finish();
}
