/**
 * @file probability.cpp
 * @brief Check local disk units, analytic mass, joint covariance and failure context.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/probability.hpp>

#include <cmath>
#include <random>
#include <type_traits>

namespace {
/// @brief Preserve mass under cyclic rotations, length scaling, translation and common velocity.
/// @details The inputs are dyadic so neither the translation nor the boost loses any bits.
void equivalent_encounters() {
    using namespace conjkit;
    using namespace std::chrono_literals;
    constexpr probability::Limits limits{{1.}, 1s};
    std::mt19937 random(2049);
    for (unsigned trial = 0; trial < 64; ++trial) {
        const Vec3 miss{0., static_cast<double>(random() % 16), static_cast<double>(random() % 8)};
        const Vec3 variances{2., 3. + random() % 64, 5. + random() % 24};
        const auto mass = [&](unsigned rotation, double scale, double shift, double boost) {
            encounter::Object a{};
            a.frame = encounter::Frame::gcrf;
            a.basis = encounter::Basis::inertial;
            for (unsigned i = 0; i < 3; ++i) {
                const auto j = (i + rotation) % 3;
                a.state.position_m[j] = shift;
                a.state.velocity_mps[j] = boost;
                a.covariance_m2[j][j] = variances[i] * scale * scale;
            }
            auto b = a;
            for (unsigned i = 0; i < 3; ++i)
                b.state.position_m[(i + rotation) % 3] += miss[i] * scale;
            b.state.velocity_mps[rotation] += 128. * scale;
            return probability::disk(a, b, HardBodyRadius{2. * scale}, encounter::Independent{},
                                     limits);
        };
        const auto original = mass(0, 1., 0., 0.);
        const auto transformed = mass(1 + trial % 2, trial % 3 ? 8. : .125, 7.e6, 7500.);
        CHECK(original && transformed && original->probability().value > 0. &&
              std::abs(transformed->probability().value / original->probability().value - 1.) <
                  1.e-12);
    }
}
} // namespace

/// @brief Two simultaneous tracks meet with unit relative variance in the encounter plane.
/// @return Nonzero on an unexpected probability, projection or diagnostic.
int main() {
    using namespace conjkit;
    using namespace std::chrono_literals;
    equivalent_encounters();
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
