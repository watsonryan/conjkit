/**
 * @file sweep.cpp
 * @brief Evaluate fixed-axis correlated encounters and finite-window crossing counts.
 * @author Watson
 */
#include <conjkit/probability.hpp>
#include <conjkit/rates.hpp>

#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <string_view>

namespace {
using namespace conjkit;

/// @brief Run one pair with equal marginal covariances and a shared fractional cross block.
/// @param speed Relative speed along X in m/s.
/// @param rho Correlation of corresponding position components.
/// @param ratio Ratio of Y variance to Z variance.
/// @param miss Offset along Z in meters.
/// @param radius Combined radius in meters.
void plane(double speed, double rho, double ratio, double miss, double radius) {
    using namespace std::chrono_literals;
    const encounter::Object a{.state = {{7.e6, 0, 0}, {0, 7500, 0}},
                              .epoch = {0},
                              .frame = encounter::Frame::gcrf,
                              .basis = encounter::Basis::inertial,
                              .covariance_m2 = {{{.5, 0, 0}, {0, .5 * ratio, 0}, {0, 0, .5}}}};
    auto b = a;
    b.state.position_m[2] = miss;
    b.state.velocity_mps[0] = speed;
    auto cross = a.covariance_m2;
    for (unsigned i = 0; i < 3; ++i)
        cross[i][i] *= rho;
    const auto result =
        probability::disk(a, b, HardBodyRadius{radius}, encounter::CrossCovariance{cross},
                          {.minimum_speed = {.125}, .maximum_offset = 1s});
    if (!result)
        std::cout << result.error().name();
    else
        std::cout << result->probability().value;
}

/// @brief Integrate inward flux through a sphere for a constant-velocity Gaussian translation.
/// @param speed Relative speed in m/s.
/// @param rho Shared correlation, giving isotropic relative variance 1 minus rho in m².
/// @param radius Combined radius in meters.
/// @param distance Distance traveled from the center to either time endpoint in meters.
void entries(double speed, double rho, double radius, double distance) {
    rates::Arc arc{};
    arc.epoch.mean.velocity_mps[0] = speed;
    for (unsigned i = 0; i < 3; ++i)
        arc.epoch.position_m2[i][i] = 1. - rho;
    const double t = distance / speed;
    const auto result = rates::integrate(arc, {-t, t}, {radius},
                                         {.max_step_s = t / 8,
                                          .relative_tolerance = 1.e-9,
                                          .absolute_tolerance = 0.,
                                          .surface = {.relative_tolerance = 1.e-10}});
    if (!result)
        std::cout << "rates.error." << static_cast<int>(result.error());
    else
        std::cout << result->evidence.nc;
}
} // namespace

/// @brief Evaluate requests in order and preserve unavailable results.
/// @param argc Argument count including the program name.
/// @param argv Use --machine to identify the compiled architecture even under translation.
/// @return Nonzero for malformed or incomplete input or an output failure.
int main(int argc, char** argv) {
    if (argc == 2 && std::string_view{argv[1]} == "--machine") {
#if defined(__aarch64__) || defined(_M_ARM64)
        std::cout << "arm64\n";
#elif defined(__x86_64__) || defined(_M_X64)
        std::cout << "x86_64\n";
#else
        std::cout << "other\n";
#endif
        return !std::cout;
    }
    if (argc != 1) return 2;
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    std::string method;
    unsigned row = 0;
    while (std::cin >> method) {
        double speed{}, rho{}, ratio{}, miss{}, radius{}, distance{};
        if (!(std::cin >> speed >> rho >> ratio >> miss >> radius >> distance)) return 2;
        std::cout << ++row << ' ';
        if (method == "disk")
            plane(speed, rho, ratio, miss, radius);
        else if (method == "entries")
            entries(speed, rho, radius, distance);
        else
            return 2;
        std::cout << '\n';
    }
    return !row || !std::cin.eof() || !std::cout.flush();
}
