/**
 * @file geometry_reference.cpp
 * @brief Report circular probability, ellipse and state diagnostics on verified input rows.
 * @author Watson
 */
#include <conjkit/diagnostics.hpp>

#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

/// @brief Read two states and the two lower triangular inertial position blocks per row.
/// @return Nonzero on malformed records or stream errors.
int main() {
    using namespace conjkit;
    using namespace encounter;
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    unsigned next = 1;
    std::string line;
    while (std::getline(std::cin, line)) {
        std::istringstream fields(line);
        unsigned index{};
        double radius{};
        if (!(fields >> index >> radius) || index != next++) return 2;
        std::array<Object, 2> pair{};
        for (auto& body : pair) {
            body.frame = Frame::eme2000;
            body.basis = Basis::inertial;
            for (double& x : body.state.position_m)
                fields >> x;
            for (double& x : body.state.velocity_mps)
                fields >> x;
            for (unsigned i = 0; i < 3; ++i)
                for (unsigned j = 0; j <= i; ++j) {
                    fields >> body.covariance_m2[i][j];
                    body.covariance_m2[j][i] = body.covariance_m2[i][j];
                }
        }
        std::string extra;
        if (!fields || fields >> extra) return 2;
        const double sigma = 1.e-4 * radius;
        const auto r = diagnostics::circle(pair[0], pair[1], Independent{}, {1.e-6, 60.}, {radius},
                                           {pc::PrincipalMode::fixed(64), true, sigma * sigma});
        std::cout << index;
        if (!r && r.error() == diagnostics::Failure{encounter::Error::bad_covariance}) {
            std::cout << " bad_covariance\n";
            continue;
        }
        if (!r || !r->clock_deg || !r->phase_deg || !r->miss_sigma_m) {
            std::cout << " error\n";
            continue;
        }
        const auto& p = r->principal;
        std::cout << ' ' << p.estimate.probability << ' ' << p.covariance.positive_definite << ' '
                  << p.covariance.remediated << ' ' << p.estimate.sigma_m[0] << ' '
                  << p.estimate.sigma_m[1] << ' ' << *r->clock_deg << ' ' << radius << ' '
                  << r->geometry.miss_m << ' ' << *r->miss_sigma_m;
        for (double sigma_m : r->rtn_sigma_m)
            std::cout << ' ' << sigma_m;
        std::cout << ' ' << r->primary_condition << ' ' << r->secondary_condition << ' '
                  << r->combined_condition << ' ' << r->projected_condition << ' ' << *r->phase_deg
                  << '\n';
    }
    return next == 1 || !std::cin.eof() || !std::cout;
}
