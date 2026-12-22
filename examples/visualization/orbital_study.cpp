/**
 * @file orbital_study.cpp
 * @brief Compare native orbital stages and render a sampled crossing-rate curve.
 * @author Watson
 */
#include <conjkit/elrod.hpp>
#include <conjkit/multistep.hpp>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace conjkit;

/// @brief Two intersecting circular orbits with isotropic uncertainties.
/// @return Common inertial means, independent covariances and a combined spherical radius.
multistep::Study encounter_case() {
    multistep::Study study{};
    auto& e = study.encounter;
    const double speed = std::sqrt(e.mu_m3_s2 / 7000000.);
    e.primary = {{7000000., 0., 0.}, {0., speed, 0.}};
    e.secondary = {{7000000., 0., 0.}, {0., 0., speed}};
    for (unsigned i = 0; i < 6; ++i)
        e.primary_covariance[i][i] = e.secondary_covariance[i][i] = i < 3 ? 50. : .00001;
    e.radius_m = 5.;
    return study;
}

/// @brief Render the rate samples in milliseconds about the input epoch.
/// @param result Successful time integration with a positive peak.
/// @return True if both axes are resolved and output succeeds.
bool plot(const hall::Result& result) {
    const auto& data = result.samples;
    if (data.size() < 2) return false;
    const double start = data.front().time_s, stop = data.back().time_s;
    double peak = 0;
    for (const auto& point : data)
        peak = std::max(peak, point.rate.per_s);
    if (!(peak > 0 && stop > start)) return false;
    std::cout << std::setprecision(5)
              << R"(<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 820 410" role="img">
<title>Expected inward crossing rate for two intersecting circular orbits</title>
<rect width="820" height="410" fill="white"/>
<g font-family="sans-serif" fill="#132f43">
<text x="86" y="37" font-size="21" font-weight="bold">Inward crossings per second</text>
<text x="86" y="61" font-size="14">Synthetic encounter · 3D integration · expected count )"
              << result.evidence.nc << "</text>\n";
    for (unsigned i = 0; i <= 4; ++i) {
        const double ratio = i * .25, x = 86 + 680 * ratio, y = 320 - 230 * ratio;
        std::cout << "<path d=\"M86 " << y << "h680\" stroke=\"#dce4e6\"/>\n"
                  << "<text x=\"75\" y=\"" << y + 5 << "\" text-anchor=\"end\">" << ratio * peak
                  << "</text>\n"
                  << "<text x=\"" << x << "\" y=\"346\" text-anchor=\"middle\">"
                  << 1000. * std::lerp(start, stop, ratio) << "</text>\n";
    }
    std::cout << "<polyline stroke=\"#08796d\" stroke-width=\"3\" fill=\"none\" points=\"";
    for (const auto& point : data)
        std::cout << 86 + 680 * (point.time_s - start) / (stop - start) << ','
                  << 320 - 230 * point.rate.per_s / peak << ' ';
    std::cout << "\"/><text x=\"426\" y=\"385\" text-anchor=\"middle\">Time from epoch "
                 "(ms)</text></g></svg>\n";
    return bool(std::cout);
}
} // namespace

/// @brief Evaluate automatic selection, then explicitly compare all three analytical stages.
/// @param argc Argument count including executable name.
/// @param argv Optional --svg for the numerical integration history.
/// @return Zero for a consistent study and successful output.
int main(int argc, char** argv) {
    if (argc > 2 || (argc == 2 && std::string_view(argv[1]) != "--svg")) return 2;
    const auto study = encounter_case();
    // Independent position and velocity draws give an exactly zero cross block.
    multistep::Options compare;
    compare.velocity_check = multistep::VelocityCheck::diagonal;
    const auto automatic = multistep::run(study, compare);
    if (!automatic || automatic->trace.review || !automatic->trace.pc || !automatic->geometry)
        return 3;
    const auto paired =
        pc::elrod(automatic->geometry->plane, HardBodyRadius{study.encounter.radius_m});
    compare.plan.integral = sequence::Mode::force;
    const auto all = multistep::run(study, compare);
    if (!paired || !all || !all->trace.reduction || !all->trace.integral || !all->integral ||
        !*all->integral)
        return 4;
    const double exact = -std::expm1(-.125);
    const auto& reduced = all->trace.reduction->estimate;
    const auto& integrated = **all->integral;
    if (std::abs(*automatic->trace.pc / exact - 1) > 1e-12 ||
        std::abs(paired->probability / exact - 1) > 1e-12 ||
        std::abs(reduced.nc / exact - 1) > 1e-6 ||
        std::abs(integrated.evidence.nc / exact - 1) > 1e-6 || integrated.evidence.pc)
        return 5;
    if (argc == 2) return plot(integrated) ? 0 : 6;
    std::cout << std::setprecision(13) << "Automatic method "
              << static_cast<int>(automatic->trace.adopted) / 10. << "\nPlane Pc "
              << *automatic->trace.pc << "\nElrod Pc " << paired->probability << "\nHall 2D Nc "
              << reduced.nc << "\nHall 3D Nc " << integrated.evidence.nc << '\n';
    return !std::cout;
}
