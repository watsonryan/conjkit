/**
 * @file encounter_pc.cpp
 * @brief Prepare an elongated encounter and evaluate its Gaussian disk probability.
 * @author Watson
 */
#include <conjkit/encounter.hpp>
#include <conjkit/pc.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>

/// @brief Project two RTN position blocks and integrate a one-meter disk.
/// @return Zero when the probability agrees with independent disk moments.
int main() {
    using namespace conjkit;
    const encounter::Object a{
        .state = {.position_m = {4200000, 5600000, 0}, .velocity_mps = {-6000, 4500, 0}},
        .epoch = Instant{0},
        .frame = encounter::Frame::gcrf,
        .basis = encounter::Basis::rtn,
        .covariance_m2 = {{{1073741824., 0, 0}, {0, 3, 0}, {0, 0, 2}}}};
    const encounter::Object b{
        .state = {.position_m = {4223996, 5632003, 5}, .velocity_mps = {-6000, 4500, 5}},
        .epoch = a.epoch,
        .frame = a.frame,
        .basis = encounter::Basis::rtn,
        .covariance_m2 = {{{2, 0, 0}, {0, 2, 0}, {0, 0, 2}}}};
    constexpr encounter::Independent independent{};
    constexpr encounter::Limits limits{.min_speed_mps = 1., .max_abs_offset_s = 2.};
    constexpr double radius_m = 1.;
    const auto geometry = encounter::prepare(a, b, independent, limits);
    if (!geometry) return 1;
    const auto result = pc::disk(geometry->plane, HardBodyRadius{radius_m});
    if (!result) return 2;
    std::cout << std::setprecision(17) << "Pc = " << result->probability << '\n';
    // The exact principal means are 40000 and 5 m. The variances are 2^30+2 and 5 m².
    constexpr double moments = 2.9237417904397513e-7;
    return std::abs(result->probability / moments - 1.) <= 1.e-12 ? 0 : 3;
}
