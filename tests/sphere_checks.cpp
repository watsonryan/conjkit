/**
 * @file sphere_checks.cpp
 * @brief Integer witnesses for definite geometric claims on a dyadic mesh.
 * @author Watson
 */
#include "reporting/subcase.hpp"
#include "orbital_controls.hpp"
#include <conjkit/orbital_fleet.hpp>
#include <random>
#include <cstdio>
using namespace orbital_test;
/// @brief Check both traversals of each cubic using exact integral coordinates and derivatives.
/// @return Failure on missing witnesses, incorrect inclusion or wrong direction.
int main() {
    std::mt19937 rng{141560};
    unsigned probes = 0, unresolved = 0, unknown_trend = 0, wrong = 0;
    const auto b = polynomial("B", zero);
    for (unsigned k = 0; k < 2048; ++k) {
        std::array<std::array<int, 4>, 3> coefficients{};
        for (auto& axis : coefficients)
            for (auto& v : axis)
                v = int(rng() % 17) - 8;
        const auto a = polynomial("A", [&](double t) {
            io::State s{};
            for (unsigned i = 0; i < 3; ++i) {
                const auto [p, q, r, u] = coefficients[i];
                s.position_m[i] = p + t * (q + t * (r + t * u));
                s.velocity_m_s[i] = q + t * (2 * r + t * 3 * u);
            }
            return s;
        });
        const double radius = 1 + rng() % 32;
        const std::array shapes{
            std::optional{schedule::Sweep{screen::Sphere{radius}, screen::Sphere{radius}}}};
        const auto l = pair(a, b);
        for (auto mode : {orbital_fleet::Mode::indexed, orbital_fleet::Mode::exhaustive}) {
            const auto study =
                orbital_fleet::scan({l, shapes, volume_id, {1.e-5, 35, 8191}, 10}, mode);
            if (!study || study->pairs.size() != 1) return 2;
            const auto& cells = study->pairs[0].detail.cells;
            auto it = cells.begin();
            for (std::int64_t j = 0; j <= 64; ++j) {
                while (it != cells.end() && it->end_fraction < j / 64.)
                    ++it;
                if (it == cells.end() || it->begin_fraction > j / 64.) return 3;
                ++probes;
                constexpr std::int64_t d = 32;
                const auto n = 3 * j;
                std::int64_t squared = 0, slope = 0;
                for (const auto& [p, q, r, u] : coefficients) {
                    const auto x = p * d * d * d + n * (q * d * d + n * (r * d + n * u));
                    const auto v = q * d * d + n * (2 * r * d + 3 * n * u);
                    squared += x * x;
                    slope += x * v;
                }
                const auto radius_scaled = std::int64_t(radius) * d * d * d;
                const bool inside = squared <= radius_scaled * radius_scaled;
                using enum screen::RangeTrend;
                if (it->occupancy == screen::Occupancy::unresolved)
                    ++unresolved;
                else if (inside != (it->occupancy == screen::Occupancy::inside))
                    ++wrong;
                if (it->trend == possible_stationary)
                    ++unknown_trend;
                else if ((it->trend == increasing && slope <= 0) ||
                         (it->trend == decreasing && slope >= 0) ||
                         (it->trend == plateau && slope != 0))
                    ++wrong;
            }
        }
    }
    std::printf("seed=141560 probes=%u unresolved=%u unknown_trend=%u wrong=%u\n", probes,
                unresolved, unknown_trend, wrong);
    CHECK(probes == 266240 && !wrong && unresolved < probes && unknown_trend < probes);
    report_subcase("f4.integer", 0, 0);
    return finish();
}
