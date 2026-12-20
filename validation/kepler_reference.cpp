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
#include <string>

using namespace conjkit::sdmc;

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
    KeplerAudit audit{};
    const auto study = prepare_kepler(plan, blocks, audit);
    if (!study) return 3;
    const unsigned clipped = audit.objects[0].clipped + audit.objects[1].clipped;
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
