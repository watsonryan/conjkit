/**
 * @file kepler_reference.cpp
 * @brief Replay fixed-size equinoctial Kepler trials with the published first-entry convention.
 * @author Watson
 */
#include <conjkit/sdmc.hpp>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <string>

namespace {
using namespace conjkit::sdmc;

/// @brief Rotate two matrix columns by an orthogonal Jacobi transformation.
/// @param x First scalar component.
/// @param y Second scalar component.
/// @param c Cosine of the rotation.
/// @param s Sine of the rotation.
void rotate(double& x, double& y, double c, double s) {
    const auto before = x;
    x = c * x - s * y;
    y = s * before + c * y;
}

/// @brief Factor an equinoctial covariance, clipping negative eigenvalues as in the test model.
/// @param covariance Symmetric six-coordinate covariance in element units.
/// @param clipped Total number of negative eigenvalues over both orbits.
/// @return Square root or an unresolved eigensystem.
std::optional<Matrix6> root(Matrix6 covariance, unsigned& clipped) {
    Matrix6 vectors{};
    for (unsigned i = 0; i < 6; ++i)
        vectors[i][i] = 1.;
    for (unsigned sweep = 0; sweep < 32; ++sweep) {
        bool changed = false;
        for (unsigned i = 0; i < 6; ++i)
            for (unsigned j = i + 1; j < 6; ++j) {
                const double x = covariance[i][i], y = covariance[j][j], z = covariance[i][j];
                if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)) return {};
                if (std::abs(z) <=
                    std::numeric_limits<double>::epsilon() * std::sqrt(std::abs(x * y)))
                    continue;
                const double angle = .5 * std::atan2(2 * z, y - x);
                const double c = std::cos(angle), s = std::sin(angle);
                covariance[i][i] = c * c * x + s * s * y - 2 * c * s * z;
                covariance[j][j] = s * s * x + c * c * y + 2 * c * s * z;
                covariance[i][j] = covariance[j][i] = 0.;
                for (unsigned k = 0; k < 6; ++k) {
                    rotate(vectors[k][i], vectors[k][j], c, s);
                    if (k == i || k == j) continue;
                    rotate(covariance[k][i], covariance[k][j], c, s);
                    covariance[i][k] = covariance[k][i];
                    covariance[j][k] = covariance[k][j];
                }
                changed = true;
            }
        if (!changed) {
            for (unsigned j = 0; j < 6; ++j) {
                const double value = covariance[j][j];
                clipped += value < 0;
                const double scale = std::sqrt(std::max(value, 0.));
                for (auto& row : vectors)
                    row[j] *= scale;
            }
            return vectors;
        }
    }
    return {};
}

/// @brief Transform both inertial covariances into the native equinoctial charts.
/// @param plan Nominal Cartesian states, fixed count, time window and key.
/// @param blocks Two independent full Cartesian covariance blocks.
/// @param clipped Counter of negative eigenvalues explicitly changed to zero.
/// @return Sampling plan or an invalid mapping or eigensystem.
std::optional<Study> transform(Study plan, const std::array<Matrix6, 2>& blocks,
                               unsigned& clipped) {
    // An identity factor exposes the six Cartesian-to-element derivatives for each orbit.
    for (unsigned i = 0; i < 12; ++i)
        plan.ensemble.factor[i][i] = 1.;
    auto mapped = equinoctial(plan);
    if (!mapped) return {};
    for (unsigned body = 0; body < 2; ++body) {
        Matrix6 covariance{};
        auto& jac = mapped->ensemble.factor;
        const unsigned offset = body * 6;
        for (unsigned i = 0; i < 6; ++i)
            for (unsigned j = 0; j <= i; ++j) {
                long double total = 0;
                for (unsigned k = 0; k < 6; ++k)
                    for (unsigned l = 0; l < 6; ++l)
                        total += static_cast<long double>(jac[offset + i][offset + k]) *
                                 blocks[body][k][l] * jac[offset + j][offset + l];
                covariance[i][j] = covariance[j][i] = static_cast<double>(total);
            }
        const auto factor = root(covariance, clipped);
        if (!factor) return {};
        for (unsigned i = 0; i < 6; ++i)
            for (unsigned j = 0; j < 6; ++j)
                jac[offset + i][offset + j] = (*factor)[i][j];
    }
    return *mapped;
}
} // namespace

/// @brief Consume one frozen SI study and emit independent first-entry counts and limits.
/// @return Nonzero on malformed input, failed trials, lost coverage or a numerical error.
int main() {
    Study plan{};
    auto& s = plan.ensemble;
    auto& w = s.window;
    w.max_intervals = 65535;
    std::cin >> s.seed >> s.trials >> s.confidence >> w.mu_m3_s2 >> w.radius_m >> w.begin_s >>
        w.end_s;
    std::array<Matrix6, 2> blocks{};
    for (unsigned k = 0; k < 2; ++k) {
        for (auto& x : s.nominal[k].position_m)
            std::cin >> x;
        for (auto& x : s.nominal[k].velocity_mps)
            std::cin >> x;
        for (unsigned i = 0; i < 6; ++i)
            for (unsigned j = 0; j <= i; ++j) {
                std::cin >> blocks[k][i][j];
                blocks[k][j][i] = blocks[k][i][j];
            }
    }
    std::string extra;
    if (!std::cin || (std::cin >> extra)) return 2;
    unsigned clipped = 0;
    const auto study = transform(plan, blocks, clipped);
    if (!study) return 3;
    std::array<std::uint64_t, 100> bins{};
    std::uint64_t initial = 0, hits = 0;
    for (std::uint64_t i = 0; i < s.trials; ++i) {
        auto event = trial(*study, i);
        if (!event) {
            std::cerr << "trial " << i << " failed with error " << static_cast<int>(event.error())
                      << '\n';
            return 4;
        }
        if (event->initial_overlap)
            ++initial;
        else if (event->entry_s) {
            ++hits;
            const double fraction = (*event->entry_s - w.begin_s) / (w.end_s - w.begin_s);
            if (!(fraction >= 0. && fraction <= 1.)) return 5;
            ++bins[std::min(99u, static_cast<unsigned>(100 * fraction))];
        }
    }
    auto result = limits({s.trials, hits}, s.confidence);
    if (!result) return 6;
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10) << s.trials << ' '
              << hits << ' ' << initial << ' ' << clipped << ' ' << result->probability << ' '
              << result->central.lower << ' ' << result->central.upper;
    for (auto count : bins)
        std::cout << ' ' << count;
    std::cout << '\n';
    return !std::cout;
}
