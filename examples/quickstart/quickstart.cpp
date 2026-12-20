/**
 * @file quickstart.cpp
 * @brief Estimate disk probability for two straight tracks crossing at the input epoch.
 * @author Watson
 */
#include <conjkit/probability.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>

/// @brief Compare a local encounter to the exact centered Gaussian mass.
/// @return Nonzero for a rejected input or a relative error above 1e-12.
int main() {
    using namespace conjkit;
    using namespace std::chrono_literals;

    // Independent position errors of variance 0.5 m² per axis give relative variance 1 m².
    const encounter::Object primary{
        .state = {.position_m = {7.e6, 0, 0}, .velocity_mps = {0, 7500, 0}},
        .epoch = Instant{0},
        .frame = encounter::Frame::gcrf,
        .basis = encounter::Basis::inertial,
        .covariance_m2 = {{{.5, 0, 0}, {0, .5, 0}, {0, 0, .5}}}};
    auto secondary = primary;
    secondary.state.velocity_mps = {0, -7500, 0};

    const probability::Limits limits{.minimum_speed = {100.}, .maximum_offset = 1s};
    const auto result =
        probability::disk(primary, secondary, HardBodyRadius{1.}, encounter::Independent{}, limits);
    if (!result) {
        std::cerr << result.error().name() << '\n';
        return 1;
    }
    const auto pc = result->probability();
    std::cout << std::setprecision(12) << "Miss (m) = " << result->geometry.miss_m
              << "\nPc = " << pc.value << '\n';
    return std::abs(pc.value / -std::expm1(-.5) - 1.) > 1.e-12;
}
