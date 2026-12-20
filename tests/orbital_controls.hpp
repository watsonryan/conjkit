/**
 * @file orbital_controls.hpp
 * @brief Synthetic independent trajectory controls for bounded catalog and replacement tests.
 * @author Watson
 */
#pragma once

#include <conjkit/io/trajectory.hpp>
#include <conjkit/schedule.hpp>
#include "reporting/check.hpp"
#include <algorithm>
#include <cmath>

/// @brief Closed orbit and polynomial controls in one fixed TAI domain.
namespace orbital_test {
using namespace conjkit;
using namespace std::chrono;

/// @brief Test UTC epoch at the start of 2020.
constexpr auto origin = 2020y / January / 1;
/// @brief Pinned UTC offsets throughout the example.
constexpr std::array offsets{io::Offset{origin, 37s}};
/// @brief One-day offset schedule.
constexpr io::OffsetTable table{offsets, 2020y / January / 2};
/// @brief Identity of the analytic orbital error contract.
constexpr digest::Hash bounds_id{1, 7};
/// @brief Identity of the synthetic unit-test volume profile.
constexpr digest::Hash volume_id{2, 4};
/// @brief Explicit zero physical modeling error for exact polynomial examples.
constexpr schedule::ErrorBounds exact{0., 0.};

/// @brief Convert elapsed fixture time directly to a TAI epoch.
/// @param t Elapsed time since the synthetic epoch.
/// @return Exact input time.
inline Instant at(nanoseconds t) {
    return io::Utc{origin, t}.to_tai(37s).value();
}

/// @brief Build one block from a known analytic state law.
/// @tparam F State function of elapsed SI seconds.
/// @param first Start time in seconds.
/// @param last Stop time in seconds.
/// @param step Spacing in seconds between samples, dividing the interval exactly.
/// @param state Cartesian position and derivative at each time.
/// @return Contiguous OEM source block with independent endpoint states.
template <class F> io::Segment block(int first, int last, int step, F state) {
    io::Segment segment{};
    segment.start = {origin, seconds{first}};
    segment.stop = {origin, seconds{last}};
    segment.frame = io::Frame::gcrf;
    segment.interpolation = "HERMITE";
    segment.degree = 3;
    for (int t = first; t <= last; t += step)
        segment.samples.push_back({{origin, seconds{t}}, state(double(t))});
    return segment;
}

/// @brief Make one synthetic product from independent, one-sided data blocks.
/// @param id Provider identifier.
/// @param segments GCRF state segments in UTC order.
/// @return Owning product for the trajectory normalizer.
inline io::Oem product(std::string id, std::vector<io::Segment> segments) {
    io::Oem value{};
    value.object_id = std::move(id);
    value.segments = std::move(segments);
    return value;
}

/// @brief Enumerate a physically known circular encounter plus a third, separated object.
/// @param step Sampling step dividing 240 seconds.
/// @param phase Exact time of closest approach relative to the request start.
/// @param reverse Place the protected object last in the catalog.
/// @return Independently calculated one-sided, bounded cubic trajectories.
inline trajectory::Ledger orbit(int step = 120, double phase = 119.9, bool reverse = false) {
    constexpr double radius = 7'278'000.;
    constexpr double mu = 3.986004418e14;
    const double n = std::sqrt(mu / (radius * radius * radius));
    CHECK(2. * radius * n * n * n * n < 1.7e-5);
    const auto make = [&](std::string id, double direction, double z) {
        return product(std::move(id), {block(0, 240, step, [&](double t) {
                           const double rate = direction * n;
                           const double theta = rate * (t - phase);
                           const double x = radius * std::cos(theta), y = radius * std::sin(theta);
                           return io::State{{x, y, z}, {-rate * y, rate * x, 0.}};
                       })});
    };
    auto a = make("A", 1., 0.), b = make("B", -1., 0.), c = make("C", -1., 3000.);
    const auto bound = schedule::hermite_error(step, 8.5e-6, 5e-6, 5e-9, 5e-6).value();
    const auto expected = 1.7e-5 * std::pow(step, 4.) / 384. + 1e-5 + step * 1e-8 / 4. + 1e-5;
    CHECK(2. * bound.position_m >= expected && 2. * bound.position_m - expected < 1e-12);
    const trajectory::Source first{a, 10, 1, {}, bound, bounds_id};
    const trajectory::Source second{b, 20, 1, {}, bound, bounds_id};
    const trajectory::Source third{c, 30, 1, {}, bound, bounds_id};
    const std::array sources{reverse ? third : first, second, reverse ? first : third};
    const trajectory::Request request{at(0s), at(240s), io::Frame::gcrf, seconds{step}};
    return trajectory::normalize(sources, table, request).value();
}

/// @brief Construct two polynomial tracks with independent validity and modeling errors.
/// @param primary Object 10, the protected body.
/// @param secondary Object 20, a potential encounter.
/// @param errors Physical contract of the protected trajectory, absent if unknown.
/// @param impulses Times of protected-track burns on segment boundaries.
/// @param revision Version of the protected-body source.
/// @return A six-second example retaining gaps or maneuver edges.
inline trajectory::Ledger pair(const io::Oem& primary, const io::Oem& secondary,
                               std::optional<schedule::ErrorBounds> errors = exact,
                               std::span<const Instant> impulses = {}, std::uint64_t revision = 1) {
    const std::array sources{
        trajectory::Source{primary, 10, revision, {}, errors, bounds_id, impulses},
        trajectory::Source{secondary, 20, 1, {}, exact, bounds_id}};
    const trajectory::Request request{at(0s), at(6s), io::Frame::gcrf, 6s};
    return trajectory::normalize(sources, table, request).value();
}

/// @brief Create one polynomial OEM with a single six-second interval.
/// @tparam F Analytic state function.
/// @param id Provider object ID.
/// @param law Cartesian state and derivative as functions of SI time.
/// @return Endpoints of the polynomial trajectory.
template <class F> io::Oem polynomial(std::string id, F law) {
    return product(std::move(id), {block(0, 6, 6, law)});
}

/// @brief Return a stationary state at the inertial origin.
/// @param t Elapsed time in seconds.
/// @return Zero position and velocity at every time.
inline io::State zero(double t) {
    static_cast<void>(t);
    return {};
}

} // namespace orbital_test
