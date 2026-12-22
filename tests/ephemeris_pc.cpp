/**
 * @file ephemeris_pc.cpp
 * @brief Verify merged covariance histories, rate integration and incomplete coverage.
 * @author Watson
 */
#include <conjkit/io/ephemeris_pc.hpp>
#include "probability/orbital/ephemeris_covariance.hpp"
#include "probability/orbital/ephemeris_search.hpp"
#include "reporting/check.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <string_view>
#include <variant>

namespace {
using namespace conjkit;
using namespace conjkit::ephemeris_pc;
using namespace std::chrono_literals;

/// @brief Common inertial frame for the two synthetic products.
constexpr auto frame = encounter::Frame::gcrf;
/// @brief Shared study limits and single-entry assertion for the straight example.
constexpr Options settings{
    .max_spacing = 30s,
    .integration = {.max_step_s = .25, .probability = rates::Probability::single_entry}};
/// @brief Explicit model for synthetic trajectories that supply only position errors.
constexpr Options reduced{.max_spacing = settings.max_spacing,
                          .integration = settings.integration,
                          .transport = Transport::position_only};
/// @brief An absolute epoch large enough to lose nanoseconds if converted to double directly.
constexpr std::int64_t epoch = 1'800'000'000'000'000'001;

/**
 * @brief Construct an exact synthetic TAI time.
 * @param seconds Integer SI seconds from the common epoch.
 * @return Absolute TAI timestamp.
 */
constexpr Instant time_at(int seconds) {
    return {epoch + std::int64_t{seconds} * 1'000'000'000};
}

/**
 * @brief Construct an isotropic inertial ephemeris sample.
 * @param t Whole seconds relative to the common epoch.
 * @param x Offset along the encounter axis in meters.
 * @param speed Speed along the encounter axis in meters per second.
 * @param variance Position variance in square meters.
 * @return Sample for one trajectory.
 */
Sample knot(int t, double x, double speed, double variance = .5) {
    Covariance3 p{};
    for (int i = 0; i < 3; ++i)
        p[i][i] = variance;
    return Sample{time_at(t), {{7e6 + x, 0, 0}, {speed, 0, 0}}, p};
}

/**
 * @brief Evaluate a common one-meter sphere on two synthetic independent tracks.
 * @param a Ordered primary samples.
 * @param b Ordered secondary samples.
 * @param window Requested TAI interval.
 * @param options Study and coverage limits.
 * @return Coverage report or structural fault.
 */
auto run(std::span<const Sample> a, std::span<const Sample> b, TcaWindow window,
         Options options = reduced) {
    return evaluate({1, frame, a}, {2, frame, b}, window, {1.}, encounter::Independent{}, options);
}

/// @brief Compare drift on unequal grids with closed form and clipped-window integrals.
void merged() {
    const std::array a{knot(-10, 0, 0), knot(-1, 0, 0), knot(10, 0, 0)};
    const std::array b{knot(-10, -10, 1), knot(0, 0, 1), knot(2, 2, 1), knot(10, 10, 1)};
    const auto full = run(a, b, *TcaWindow::between(time_at(-10), time_at(10)));
    CHECK(full && full->total && full->segments.size() == 4 && full->unavailable == 0);
    if (!full || !full->total) return;
    CHECK(std::abs(full->total->nc + std::expm1(-.5)) < 1e-7);
    CHECK(full->total->pc == full->total->nc);
    CHECK(full->segments[0].begin == time_at(-10) && full->segments[3].end == time_at(10));
    for (std::size_t i = 0; i < 4; ++i) {
        const auto& s = full->segments[i];
        CHECK(s.history && s.status == Status::integrated && !s.fault);
        if (i) CHECK(s.begin == full->segments[i - 1].end);
    }
    const auto clipped =
        run(a, b, *TcaWindow::between({epoch - 500'000'000}, {epoch + 500'000'000}));
    CHECK(clipped && clipped->total && clipped->segments.size() == 2);
    CHECK(clipped && clipped->total && std::abs(clipped->total->nc - .11848681680687017) < 1e-8);
    CHECK(clipped && clipped->segments.front().history &&
          clipped->segments.front().history->samples.back().time_s == .5);
}

/// @brief Preserve uncovered edges, explicit gaps and invalid covariance without extrapolation.
void gaps() {
    std::array a{knot(-2, 0, 0), knot(0, 0, 0), knot(2, 0, 0)};
    std::array b{knot(-3, -3, 1), knot(-1, -1, 1), knot(3, 3, 1)};
    a[1].gap_before = true;
    const auto window = *TcaWindow::between(time_at(-4), time_at(4));
    const auto partial = run(a, b, window);
    CHECK(partial && !partial->total && partial->segments.size() == 7 && partial->unavailable == 6);
    if (!partial || partial->segments.size() != 7) return;
    CHECK(partial->segments[0].status == Status::missing_both);
    CHECK(partial->segments[1].status == Status::missing_primary);
    CHECK(partial->segments[2].status == Status::gap_primary);
    CHECK(partial->segments[4].status == Status::integrated && partial->covered_nc > 0);
    a[1].gap_before = false;
    b[1].position_m2.reset();
    const auto missing = run(a, b, *TcaWindow::between(time_at(-2), time_at(2)));
    CHECK(missing && !missing->total &&
          missing->segments.front().status == Status::missing_covariance);
    b[1] = knot(-1, -1, 1, -.1);
    const auto bad = run(a, b, *TcaWindow::between(time_at(-2), time_at(2)));
    CHECK(bad && !bad->total && bad->segments.front().status == Status::invalid_sample);
    b[1] = knot(-1, -1, 1);
    auto options = reduced;
    options.max_spacing = 3s;
    const auto loose = run(a, b, *TcaWindow::between(time_at(-2), time_at(2)), options);
    CHECK(loose && !loose->total && loose->segments.back().status == Status::spacing_limit);
    options = reduced;
    options.integration.max_nodes = 2;
    const auto fault = run(a, b, *TcaWindow::between(time_at(-2), time_at(2)), options);
    CHECK(fault && !fault->total && fault->segments[0].fault == rates::Error::work_limit);
}

/// @brief Check inward transport during contraction against a Maxwell CDF difference.
void contraction() {
    const std::array a{knot(0, 0, 0, 2.), knot(2, 0, 0, .5)};
    const auto omitted = run(a, a, *TcaWindow::between(time_at(0), time_at(2)), settings);
    CHECK(omitted && !omitted->total && omitted->unavailable == 1 && omitted->curve.empty() &&
          omitted->segments.front().status == Status::missing_velocity_covariance);
    const auto result = run(a, a, *TcaWindow::between(time_at(0), time_at(2)));
    const auto cdf = [](double z) {
        return std::erf(z / std::numbers::sqrt2) -
               std::sqrt(2 / std::numbers::pi) * z * std::exp(-.5 * z * z);
    };
    CHECK(result && result->total && std::abs(result->total->nc - (cdf(1.) - cdf(.5))) < 1e-7);
    const std::array expand{knot(0, 0, 0, .5), knot(2, 0, 0, 2.)};
    const auto outgoing = run(expand, expand, *TcaWindow::between(time_at(0), time_at(2)));
    CHECK(outgoing && outgoing->total && outgoing->total->nc == 0.);
}

/// @brief Verify that two full passes do not produce an unlabeled summed probability.
void repeated() {
    const std::array a{knot(-8, 0, 0), knot(0, 0, 0), knot(8, 0, 0)};
    const std::array b{knot(-8, 19.5, -8), knot(0, -12.5, 0), knot(8, 19.5, 8)};
    auto options = reduced;
    options.integration.probability = rates::Probability::count_only;
    options.single_entry_per_segment = true;
    options.single_entry_per_passage = true;
    const auto result = run(a, b, *TcaWindow::between(time_at(-8), time_at(8)), options);
    CHECK(result && result->total && !result->total->pc && result->pc_lower);
    CHECK(result && result->total && std::abs(result->total->nc + 2 * std::expm1(-.5)) < 1e-7);
    CHECK(result && result->pc_lower && std::abs(*result->pc_lower + std::expm1(-.5)) < 1e-7);
    CHECK(result && result->passages.size() == 2 && result->curve.back().pc_independent);
    CHECK(result && result->pc_independent &&
          std::abs(*result->pc_independent + std::expm1(-1.)) < 1.e-7);
}

/// @brief Return a diagonal matrix with three equal diagonal entries.
/// @param value Variance or velocity-position covariance per axis.
/// @return Isotropic matrix in the common axes.
Covariance3 isotropic(double value) {
    return {{{value, 0., 0.}, {0., value, 0.}, {0., 0., value}}};
}

/// @brief Represent half the relative covariance on each of two independent, centered tracks.
/// @param t Seconds from the shared epoch.
/// @param a Relative position variance.
/// @param b Relative velocity-position covariance.
/// @param c Relative velocity variance.
/// @return One of two identical full-state knots.
Sample centered(double t, double a, double b, double c) {
    return {Instant{epoch + std::llround(t * 1.e9)},
            {{7.e6, 0., 0.}, {}},
            isotropic(.5 * a),
            false,
            Velocity{isotropic(.5 * b), isotropic(.5 * c)}};
}

/// @brief Occupancy of a unit sphere for a centered isotropic Gaussian.
/// @param variance Per-axis relative position variance.
/// @return Maxwell cumulative probability at unit radius.
double occupancy(double variance) {
    const double z = 1. / std::sqrt(variance);
    return std::erf(z / std::numbers::sqrt2) -
           std::sqrt(2 / std::numbers::pi) * z * std::exp(-.5 * z * z);
}

/// @brief Missing velocity uncertainty and explicitly deterministic velocity are distinct inputs.
void model_selection() {
    const std::array positions{knot(0, 0, 0), knot(1, 0, 0)};
    auto complete = positions;
    for (auto& s : complete)
        s.velocity = Velocity{};
    const auto window = *TcaWindow::between(time_at(0), time_at(1));
    for (auto transport : {Transport::sampled, Transport::ballistic}) {
        auto options = settings;
        options.transport = transport;
        const auto fixed = run(complete, complete, window, options);
        CHECK(fixed && fixed->total && fixed->total->nc == 0.);
        const auto mixed = run(complete, positions, window, options);
        CHECK(mixed && !mixed->total &&
              mixed->segments[0].status == Status::missing_velocity_covariance &&
              mixed->segments[0].covariance_mismatch == std::array{false, true});
    }
    const auto discarded = run(positions, complete, window, reduced);
    CHECK(discarded && !discarded->total &&
          discarded->segments[0].status == Status::unexpected_velocity_covariance &&
          discarded->segments[0].covariance_mismatch == std::array{false, true});
    auto options = settings;
    options.orbital = Orbital{};
    const auto orbital = run(positions, positions, window, options);
    CHECK(orbital && !orbital->total &&
          orbital->segments[0].status == Status::missing_velocity_covariance &&
          orbital->segments[0].covariance_mismatch == std::array{true, true});
    options.transport = Transport::position_only;
    CHECK(run(positions, positions, window, options) == std::unexpected(Error::invalid_options));
}

/// @brief Validate asynchronous covariance grids, clipped original brackets and actual mean motion.
void position_ledger() {
    namespace tr = trajectory;
    tr::NativeProduct a, b;
    a.object_id = "A";
    b.object_id = "B";
    const auto axes = ReferenceFrame::gcrf;
    auto& first = a.segments.emplace_back();
    auto& second = b.segments.emplace_back();
    first.frame = second.frame = axes;
    first.profile = tr::Profile::cubic;
    second.profile = tr::Profile::linear;
    for (int t : {0, 1, 4})
        first.samples.push_back({time_at(t), knot(t, t, 1.).state});
    for (int t : {0, 3, 4})
        second.samples.push_back({time_at(t), knot(t, t, -6.).state});
    for (int t : {0, 4})
        first.covariances.push_back({time_at(t), axes, isotropic(2.5 - .5 * t)});
    for (int t : {0, 2, 4})
        second.covariances.push_back({time_at(t), axes, isotropic(2.5 - .5 * t)});
    const std::array sources{tr::NativeSource{a, 1, 1}, tr::NativeSource{b, 2, 1}};
    const auto ledger = [&] {
        return tr::normalize(
                   sources,
                   {{epoch + 500'000'000}, {epoch + 3'500'000'000}, axes, settings.max_spacing})
            .value();
    };
    const auto study = [&](Options options) {
        return evaluate(ledger(), {1.}, encounter::Independent{}, options);
    };
    auto options = settings;
    for (auto transport : {Transport::sampled, Transport::ballistic}) {
        options.transport = transport;
        const auto missing = study(options);
        CHECK(missing && !missing->total && missing->unavailable == 4 &&
              missing->segments[0].status == Status::missing_velocity_covariance &&
              missing->segments[0].covariance_mismatch == std::array{true, true});
    }
    options = settings;
    options.orbital = Orbital{};
    const auto orbital = study(options);
    CHECK(orbital && !orbital->total &&
          orbital->segments[0].status == Status::missing_velocity_covariance &&
          orbital->segments[0].covariance_mismatch == std::array{true, true});

    // Identical nominal paths. The relative variance is 5 - t over [0.5, 3.5].
    const auto contraction = study(reduced);
    CHECK(contraction && contraction->transport == Transport::position_only && contraction->total &&
          contraction->segments.size() == 4 &&
          std::abs(contraction->total->nc - (occupancy(1.5) - occupancy(4.5))) < 1e-7);
    // The far endpoint remains mandatory, even with the final half-second clipped away.
    first.covariances.back().matrix_si = isotropic(-.01);
    const auto invalid = study(reduced);
    CHECK(invalid && !invalid->total && invalid->unavailable == 4 &&
          invalid->segments[0].status == Status::invalid_sample);

    // Relative displacement t - 2 m and constant relative covariance I. The linear track's
    // measured velocity is deliberately wrong, so the secant must supply the physical rate.
    for (auto* segment : {&first, &second})
        for (auto& q : segment->covariances)
            q.matrix_si = isotropic(.5);
    for (auto& sample : second.samples)
        sample.state.position_m[0] = 2. * sample.state.position_m[0] - 7e6 - 2.;
    const auto drift = study(reduced);
    const rates::Arc reference{{{{-1.5, 0., 0.}, {1., 0., 0.}}, isotropic(1.)}};
    const auto analytic = rates::integrate(reference, {0., 3.}, {1.}, reduced.integration);
    CHECK(drift && drift->total && analytic &&
          std::abs(drift->total->nc - analytic->evidence.nc) < 1e-7);
    Covariance6 deterministic{};
    for (unsigned i = 0; i < 3; ++i)
        deterministic[i][i] = .5;
    for (auto& q : first.covariances)
        q.matrix_si = deterministic;
    const auto mixed = study(reduced);
    CHECK(mixed && !mixed->total &&
          mixed->segments.front().status == Status::unexpected_velocity_covariance &&
          mixed->segments.front().covariance_mismatch == std::array{true, false});
    for (auto& q : second.covariances)
        q.matrix_si = deterministic;
    const auto fixed = study(settings);
    CHECK(fixed && fixed->total && analytic &&
          std::abs(fixed->total->nc - analytic->evidence.nc) < 1e-7);
    // Only the second source bracket touches this position-only endpoint.
    second.covariances.back().matrix_si = isotropic(.5);
    const auto partial = study(settings);
    CHECK(partial && !partial->total && partial->unavailable == 2 &&
          partial->segments[1].status == Status::integrated &&
          partial->segments[2].status == Status::missing_velocity_covariance &&
          partial->segments[2].covariance_mismatch == std::array{false, true});
    first.covariances.clear();
    const auto absent = study(reduced);
    CHECK(absent && !absent->total && absent->segments[0].status == Status::missing_covariance &&
          absent->segments[0].covariance_mismatch == std::array{false, true});
}

/// @brief Independently check endpoint occupancy, ballistic transport and knot insertion.
void ballistic() {
    constexpr double c = .251;
    constexpr Options options{.max_spacing = 1s, .integration = {.max_step_s = .1}};
    const auto sample = [](double t) { return centered(t, 1. - t + c * t * t, -.5 + c * t, c); };
    const auto window = *TcaWindow::between(time_at(0), time_at(1));
    const std::array coarse{sample(0.), sample(1.)};
    const double lower = occupancy(c) - occupancy(1.);
    const rates::Arc arc{{{}, isotropic(1.), isotropic(-.5), isotropic(c)}};
    const auto reference = rates::integrate(arc, {0., 1.}, {1.}, options.integration);
    CHECK(reference && std::abs(reference->evidence.nc - lower) < 1.e-8);
    if (!reference) return;
    for (int n : {1, 2, 4, 8, 16, 32}) {
        std::vector<Sample> rows;
        for (int i = 0; i <= n; ++i)
            rows.push_back(sample(double(i) / n));
        for (auto first : {std::span<const Sample>{rows}, std::span<const Sample>{coarse}}) {
            const auto report = run(first, rows, window, options);
            CHECK(report && !report->segments.empty() && !report->unavailable && report->total &&
                  !report->total->pc && report->total->pc_upper == std::min(1., report->total->nc));
            if (report)
                for (const auto& s : report->segments)
                    CHECK(s.history && !s.history->samples.empty() &&
                          s.status == Status::integrated);
            CHECK(report && report->total &&
                  std::abs(report->total->nc - .5380618494517481) <= 1.e-6);
            CHECK(report && report->total && report->total->pc_upper + 1.e-8 >= lower);
            CHECK(report && report->total &&
                  std::abs(report->total->nc - reference->evidence.nc) < 1.e-8);
        }
    }
    auto bounded = options;
    bounded.max_covariance_splits = 0;
    const auto incomplete = run(coarse, coarse, window, bounded);
    CHECK(incomplete && !incomplete->total && incomplete->curve.empty() &&
          incomplete->segments.front().status == Status::unresolved_interpolant);
    auto physical = options;
    physical.transport = Transport::ballistic;
    const auto transported = run(coarse, coarse, window, physical);
    CHECK(transported && transported->total &&
          std::abs(transported->total->nc - reference->evidence.nc) < 1.e-8);
    auto mismatch = coarse;
    (*mismatch.back().position_m2)[0][0] *= 1.001;
    const auto rejected = run(coarse, mismatch, window, physical);
    CHECK(rejected && !rejected->total &&
          rejected->segments.front().status == Status::inconsistent_transport);
    for (auto& q : mismatch)
        q.velocity.reset();
    const auto no_velocity = run(mismatch, mismatch, window, physical);
    CHECK(no_velocity && !no_velocity->total &&
          no_velocity->segments.front().status == Status::missing_velocity_covariance);
}

/// @brief Reverse time to recover outward flux and check the net change in occupancy.
void balance() {
    constexpr Options options{.max_spacing = 1s, .integration = {.max_step_s = .05}};
    const auto window = *TcaWindow::between(time_at(0), time_at(1));
    // A=1-.2t+.14t²-.3t²(3-2t), B=A'/2 and positive residual velocity variance.
    const std::array a{centered(0., 1., -.1, .5), centered(1., .64, .04, .5)};
    const std::array reverse{centered(0., .64, -.04, .5), centered(1., 1., .1, .5)};
    const std::array split{a.front(), centered(.5, .785, -.255, .5), a.back()};
    const auto incoming = run(a, a, window, options);
    const auto outgoing = run(reverse, reverse, window, options);
    const auto refined = run(a, split, window, options);
    CHECK(incoming && incoming->total && outgoing && outgoing->total && refined && refined->total);
    if (!incoming || !incoming->total || !outgoing || !outgoing->total || !refined ||
        !refined->total)
        return;
    CHECK(outgoing->total->nc > 0.);
    CHECK(std::abs(incoming->total->nc - outgoing->total->nc - (occupancy(.64) - occupancy(1.))) <
          1.e-8);
    CHECK(std::abs(incoming->total->nc - refined->total->nc) < 1.e-8);

    // The final endpoint is valid, but these small velocity variances cannot
    // support the large position-variance change under the cubic interpolant.
    const std::array broken{centered(0., 1., 0., .001), centered(1., 1., 0., .001),
                            centered(2., 4., 0., .001)};
    const auto partial = run(broken, broken, *TcaWindow::between(time_at(0), time_at(2)), options);
    CHECK(partial && partial->unavailable == 1 && partial->covered_nc > 0. &&
          partial->segments.front().history && !partial->segments.back().history &&
          partial->segments.back().status == Status::invalid_interpolant && !partial->total &&
          partial->curve.empty());

    // Here both endpoints and the midpoint are valid but A(3/4) is negative.
    const std::array interior{centered(0., 1., 10., 101.), centered(1., 1., 10., 101.)};
    const auto unresolved = run(interior, interior, window, options);
    CHECK(unresolved && !unresolved->total && unresolved->unavailable == 1 &&
          unresolved->segments.front().status == Status::invalid_interpolant);
    const std::array negative{centered(0., 1., -4., 17.), centered(1., 1., 4., 17.)};
    const auto midpoint = run(negative, negative, window, options);
    CHECK(midpoint && !midpoint->total && !midpoint->pc_lower && !midpoint->pc_independent &&
          midpoint->passages.empty() && midpoint->curve.empty() &&
          midpoint->segments.front().status == Status::invalid_interpolant);
}

/// @brief Preserve a nonsymmetric velocity-position cross block during ballistic transport.
void coupled() {
    constexpr Options options{.max_spacing = 2s, .integration = {.max_step_s = .125}};
    const Covariance3 a{{{1., .04, -.03}, {.04, 1.05, .02}, {-.03, .02, .9}}};
    const Covariance3 b{{{-.08, .09, .03}, {-.02, .03, -.04}, {.01, .08, -.11}}};
    const Covariance3 c{{{.25, -.02, .03}, {-.02, .22, .01}, {.03, .01, .26}}};
    const auto sample = [&](int t) {
        auto s = centered(t, 0., 0., 0.);
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j) {
                const double d = b[i][j] + b[j][i];
                (*s.position_m2)[i][j] = .5 * (a[i][j] + t * (d + t * c[i][j]));
                s.velocity->cross_m2ps[i][j] = .5 * (b[i][j] + t * c[i][j]);
                s.velocity->marginal_m2ps2[i][j] = .5 * c[i][j];
            }
        return s;
    };
    const std::array coarse{sample(0), sample(2)};
    const std::array split{sample(0), sample(1), sample(2)};
    const auto reference =
        rates::integrate(rates::Arc{{{}, a, b, c}}, {.25, 1.75}, {1.}, options.integration);
    const auto window = *TcaWindow::between({epoch + 250'000'000}, {epoch + 1'750'000'000});
    const auto report = run(coarse, split, window, options);
    CHECK(reference && report && report->total &&
          std::abs(reference->evidence.nc - report->total->nc) < 1.e-8);
    const auto& endpoint = coarse.back();
    const rates::Gaussian final{endpoint.state, *endpoint.position_m2,
                                endpoint.velocity->cross_m2ps, endpoint.velocity->marginal_m2ps2};
    const auto& initial = coarse.front();
    const auto trajectory =
        covariance::curve({initial.state, *initial.position_m2, initial.velocity->cross_m2ps,
                           initial.velocity->marginal_m2ps2},
                          final, 2.);
    for (double t : {.125, .5, 1.25, 1.875}) {
        const auto mid = covariance::evaluate(trajectory, t / 2.);
        constexpr double dt = 1. / 1024.;
        const auto left = covariance::evaluate(trajectory, (t - dt) / 2.);
        const auto right = covariance::evaluate(trajectory, (t + dt) / 2.);
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j) {
                const double derivative = b[i][j] + b[j][i] + 2 * t * c[i][j];
                CHECK(std::abs(2 * mid.position_m2[i][j] - a[i][j] -
                               t * (derivative - t * c[i][j])) < 1e-14);
                CHECK(std::abs(2 * mid.velocity_position_m2ps[i][j] - b[i][j] - t * c[i][j]) <
                      1e-14);
                CHECK(std::abs(2 * mid.velocity_m2ps2[i][j] - c[i][j]) < 1e-14);
                CHECK(std::abs((right.position_m2[i][j] - left.position_m2[i][j]) / dt -
                               derivative) < 1e-12);
            }
    }
}

/// @brief An isotropic stationary full Gaussian has constant analytical entry rate.
void full_state() {
    std::array a{knot(0, 0, 0), knot(1, 0, 0), knot(2, 0, 0)};
    for (auto& q : a)
        q.velocity = Velocity{{}, *q.position_m2};
    auto options = settings;
    options.integration.probability = rates::Probability::count_only;
    auto result = evaluate({1, frame, a}, {2, frame, a}, {1.}, encounter::Independent{}, options);
    // Surface area times a 3-D Gaussian density times E[(-v_r)+].
    const double rate = std::exp(-.5) / std::numbers::pi;
    CHECK(result && result->total && std::abs(result->total->nc / (2 * rate) - 1.) < 1.e-12);
    CHECK(result && !result->curve.empty() && result->curve.back().nc == result->total->nc);
    if (!result || !result->total) return;
    for (const auto& row : result->curve) {
        const auto t =
            result->segments[row.segment].history->samples[row.sample].time_s + row.segment;
        CHECK(std::abs(row.nc - rate * t) < 1.e-12);
        CHECK(row.pc_upper == row.nc);
    }
    auto second = a;
    second[1].velocity.reset();
    const auto missing =
        evaluate({1, frame, a}, {2, frame, second}, {1.}, encounter::Independent{}, options);
    CHECK(missing && !missing->total && missing->unavailable == 2 && missing->curve.empty());
    second[2].velocity.reset();
    const auto mixed =
        evaluate({1, frame, second}, {2, frame, second}, {1.}, encounter::Independent{}, options);
    CHECK(mixed && !mixed->total && mixed->unavailable == 2 && !mixed->segments.back().history &&
          mixed->segments.back().status == Status::missing_velocity_covariance);
    auto bad = a;
    bad[0].velocity->cross_m2ps[0][0] = 8.;
    const auto invalid =
        evaluate({1, frame, a}, {2, frame, bad}, {1.}, encounter::Independent{}, options);
    CHECK(invalid && !invalid->total && invalid->segments[0].status == Status::invalid_sample);
    bfmc::Product external{};
    external.scope = {1, 2, 3, {}, time_at(0), time_at(1), time_at(2), 1'000'000, 100};
    external.sample = {{100, 35}, .95, digest::sha256("sample")};
    external.scope.manifest = digest::sha256("manifest");
    const auto compared = compare(*result, external);
    CHECK(compared && compared->frequency == .35 && compared->limits.lower < .35 &&
          compared->limits.upper > .35);
    ++external.scope.radius_um;
    CHECK(!compare(*result, external));
}
/// @brief Build two independent, fully populated OEM products on a common UTC interval.
void products() {
    using namespace std::chrono;
    io::Oem a{};
    a.object_id = "first";
    auto& part = a.segments.emplace_back();
    const year_month_day day = 2025y / January / 1;
    const std::array offsets{io::Offset{day, 37s}};
    const io::OffsetTable table{offsets, 2025y / January / 2};
    part.frame = io::Frame::gcrf;
    part.start = {day, 0s};
    part.stop = {day, 2s};
    for (int i = 0; i <= 2; ++i) {
        const io::Utc time{day, seconds(i)};
        part.samples.push_back({time, {{7.e6, 0., 0.}, {0., 0., 0.}}});
        Covariance6 covariance{};
        for (int j = 0; j < 6; ++j)
            covariance[j][j] = .5;
        part.covariances.push_back({time, part.frame, covariance});
    }
    auto b = a;
    b.object_id = "second";
    const auto run_oem = [&] {
        return evaluate(a, b, table, {1.}, encounter::Independent{}, settings);
    };
    auto result = run_oem();
    CHECK(result && result->total &&
          std::abs(result->total->nc - 2. * std::exp(-.5) / std::numbers::pi) < 1.e-12);
    b.segments[0].usable_start = io::Utc{day, 500ms};
    const auto clipped = run_oem();
    CHECK(clipped && clipped->total &&
          std::abs(clipped->total->nc - 1.5 * std::exp(-.5) / std::numbers::pi) < 1.e-12);
    b.segments[0].covariances[1].frame = io::Frame::itrf;
    CHECK(!run_oem());
    b = a;
    CHECK(!run_oem());

    // A declared linear path uses secants even when data velocities differ.
    b.object_id = "second";
    auto& moving = b.segments.front();
    moving.interpolation = "LINEAR";
    moving.degree = 1;
    for (int i = 0; i < 3; ++i)
        moving.samples[i].state.position_m[0] += 2. * i - 2.;
    const auto linear = run_oem();
    auto path = [](double t) -> std::expected<rates::Flow, rates::Error> {
        return rates::Flow{{{2. * t - 2., 0., 0.}, {2., 0., 0.}}, isotropic(1.), {}, isotropic(1.)};
    };
    const auto direct = rates::integrate(path, {0., 2.}, {1.}, settings.integration);
    CHECK(linear && linear->total && direct &&
          std::abs(linear->total->nc - direct->evidence.nc) < 1.e-7);
    moving.interpolation = "LAGRANGE";
    moving.degree = 5;
    const auto unsupported = run_oem();
    CHECK(unsupported && !unsupported->total && unsupported->unavailable == 2 &&
          unsupported->segments[0].status == Status::unsupported_interpolation);
    moving.interpolation = "LINEAR";
    CHECK(!run_oem());

    // Inserted state epochs and clipped usable spans must preserve the
    // original covariance polynomial between the two independent OEM grids.
    part.stop = {day, 1s};
    part.samples.pop_back();
    part.samples.insert(part.samples.begin() + 1, {{day, 375ms}, part.samples.front().state});
    part.covariances.pop_back();
    part.usable_start = io::Utc{day, 125ms};
    for (int i = 0; i < 2; ++i) {
        auto& q = std::get<Covariance6>(part.covariances[i].matrix_si);
        for (int j = 0; j < 3; ++j) {
            q[j][j] = .5 * (1. - i + .251 * i * i);
            q[j + 3][j] = q[j][j + 3] = .5 * (-.5 + .251 * i);
            q[j + 3][j + 3] = .5 * .251;
        }
    }
    b = a;
    b.object_id = "second";
    const auto asynchronous = run_oem();
    const double expected = occupancy(.251) - occupancy(1. - .125 + .251 * .125 * .125);
    CHECK(asynchronous && asynchronous->total && asynchronous->segments.size() == 2 &&
          std::abs(asynchronous->total->nc - expected) < 1.e-8);
    // An inserted state knot or a usable interval hiding the invalid midpoint must not
    // recast the first few milliseconds as a new, admissible covariance interval.
    part.usable_start = io::Utc{day, 10ms};
    part.usable_stop = io::Utc{day, 30ms};
    part.samples[1].epoch = io::Utc{day, 20ms};
    for (unsigned k = 0; k < 2; ++k) {
        auto& q = std::get<Covariance6>(part.covariances[k].matrix_si);
        q[0][0] = 1.;
        q[3][0] = q[0][3] = k ? 4. : -4.;
        q[3][3] = 17.;
    }
    b = a;
    b.object_id = "second";
    const auto hidden = run_oem();
    CHECK(hidden && !hidden->total && hidden->unavailable == 2 && hidden->covered_nc == 0. &&
          hidden->segments[0].status == Status::invalid_interpolant &&
          hidden->segments[1].status == Status::invalid_interpolant);
}
/// @brief Recover a quartic covariance exactly and verify per-stencil model selection.
void search_covariance() {
    std::array<Sample, 6> rows{};
    for (int k = 0; k < 6; ++k) {
        rows[k] = knot(k, 0., 0., 1. + k * k * k * k);
        rows[k].state.position_m[1] = 7500. * k;
        rows[k].state.velocity_mps[1] = 7500.;
        rows[k].velocity.emplace();
    }
    auto options = settings;
    options.orbital.emplace();
    const Track track{1, frame, rows};
    const auto a = orbit::anchor(track, 2, time_at(2), options);
    const auto b = orbit::anchor(track, 3, time_at(2), options);
    CHECK(a && b);
    if (!a || !b) return;
    Search counts{};
    const auto compute = [&](double t) {
        return orbit::search_estimate(*a, *b, t, options.orbital->mu_m3_s2, counts);
    };
    const auto mid = compute(.5);
    CHECK(mid && mid->covariance[1][1] == 1. + 2.5 * 2.5 * 2.5 * 2.5);
    CHECK(counts.lagrange == 2 && counts.transported == 0);
    const auto exact = compute(0.);
    CHECK(exact && exact->covariance == orbit::source_matrix(rows[2]) && counts.exact == 1);
    // Only the first of the two stencils sees the nonzero velocity block.
    rows[0].velocity->marginal_m2ps2[0][0] = 1.e-6;
    CHECK(compute(.5) && counts.transported == 1 && counts.lagrange == 3);
    rows.back().velocity.reset();
    CHECK(!compute(.5));
}

/// @brief Match the independent seven-epoch CARA probe with and without velocity variance.
/// @param emit Output sampled and orbital counts for the pinned Octave comparison.
void crossing_covariance(bool emit = false) {
    for (double velocity_variance : {0., 1.e-6}) {
        std::array<Sample, 7> a{}, b{};
        unsigned i = 0;
        for (int t : {0, 2, 4, 5, 6, 8, 10}) {
            a[i] = knot(t, 0., 0., 36.);
            b[i] = knot(t, 30., 0., 64.);
            for (auto* p : {&a[i], &b[i]}) {
                p->state.position_m[1] = 7500. * t;
                p->state.velocity_mps[1] = 7500.;
                p->velocity = Velocity{};
                for (int k = 0; k < 3; ++k)
                    p->velocity->marginal_m2ps2[k][k] = velocity_variance;
            }
            b[i].state.position_m[2] = 100. * (t - 5.);
            b[i++].state.velocity_mps[2] = 100.;
        }
        const auto window = *TcaWindow::between(time_at(1), time_at(9));
        auto controls = settings;
        controls.integration.probability = rates::Probability::count_only;
        const auto run = [&] {
            return evaluate({1, frame, a}, {2, frame, b}, window, {5.}, encounter::Independent{},
                            controls);
        };
        const auto sampled = run();
        CHECK(sampled && sampled->total);
        if (sampled && sampled->total && velocity_variance == 0.)
            CHECK(std::abs(sampled->total->nc - .001699767294460627) < 2.e-16);
        controls.orbital = Orbital{};
        controls.orbital->diagnostics = false;
        const auto orbital = run();
        CHECK(orbital && orbital->total && orbital->unavailable == 0);
        if (!orbital || !orbital->total) continue;
        if (emit && sampled && sampled->total)
            std::cout << std::setprecision(17) << sampled->total->nc << ' ' << orbital->total->nc
                      << '\n';
        CHECK(orbital->remediation.clipped == 0 && orbital->search.exact > 0);
        controls.orbital->tail_sigma = 0.;
        const auto full = run();
        CHECK(full && full->total && std::abs(full->total->nc - orbital->total->nc) < 1.e-12);
        CHECK(a[3].velocity->marginal_m2ps2[2][2] == velocity_variance);
    }
}

/// @brief Guard a five-knot quartic crossing hidden by a two-knot constant radial miss.
void orbital_stencil() {
    const std::array times{-250, -125, 0, 1000, 1125};
    std::array<Sample, 5> a{}, b{};
    for (std::size_t k = 0; k < times.size(); ++k) {
        const double t = times[k] / 1000.;
        a[k] = knot(0, 0., 0., 9.);
        a[k].epoch.tai_ns += 1'000'000LL * times[k];
        a[k].state.position_m[1] = 7500. * t;
        a[k].state.velocity_mps[1] = 7500.;
        a[k].velocity = Velocity{{}, *a[k].position_m2};
        b[k] = a[k];
        // The Hermite stencil reproduces this quartic and its exact derivatives.
        // At t=0 and t=1 radial separation is 200 m and radial speed is zero.
        // At t=1/2 every relative coordinate vanishes.
        b[k].state.position_m[0] += 200. - 3200. * t * t * (1. - t) * (1. - t);
        b[k].state.velocity_mps[0] = -6400. * t * (1. - t) * (1. - 2. * t);
        b[k].state.position_m[2] = 10. * (t - .5);
        b[k].state.velocity_mps[2] = 10.;
    }
    const auto window = *TcaWindow::between({epoch + 498'000'000}, {epoch + 502'000'000});
    const auto study = [&](std::span<const Sample> p, std::span<const Sample> q, double cutoff,
                           double step) {
        Options options{.max_spacing = 1s, .orbital = Orbital{}};
        options.orbital->diagnostics = false;
        options.orbital->tail_sigma = cutoff;
        auto& integration = options.integration;
        integration.max_step_s = step;
        integration.surface.max_order = 128;
        integration.surface.relative_tolerance = 1.e-4;
        integration.surface.absolute_tolerance = 1.e-7;
        integration.relative_tolerance = 1.e-4;
        integration.max_nodes = 750'000;
        integration.absolute_tolerance = 1.e-8;
        return evaluate({1, frame, p}, {2, frame, q}, window, {3.}, encounter::Independent{},
                        options);
    };
    for (double cutoff : {0., 12.}) {
        const auto short_run =
            study(std::span{a}.subspan(2, 2), std::span{b}.subspan(2, 2), cutoff, .001);
        CHECK(short_run && !short_run->total && short_run->unavailable == 1 &&
              !short_run->segments.front().screened &&
              short_run->segments.front().fault == rates::Error::invalid_input &&
              short_run->curve.empty());
    }
    for (double step : {.001, .0005}) {
        const auto full = study(a, b, 0., step);
        const auto screened = study(a, b, 12., step);
        const auto wider = study(a, b, 18., step);
        CHECK(wider && wider->total && wider->omitted.empty() && !wider->quality.numerical &&
              wider->quality.omitted_upper == 0. && wider->evaluated.size() == 1);
        CHECK(wider && wider->total && std::abs(wider->total->nc - .000425807981463496) < 1.e-10);
        CHECK(wider && wider->evaluated.front().origin == window.earliest() &&
              wider->evaluated.front().begin_s == 0. && wider->evaluated.front().end_s == .004);
        // Independent angular and temporal quadrature on 65 measured Gaussian states.
        CHECK(full && full->total && full->total->nc > 0. && full->unavailable == 0);
        CHECK(full && full->total && std::abs(full->total->nc - .000425807981463496) < 1.e-10);
        CHECK(full && full->total && screened && screened->total && !screened->unavailable &&
              !screened->segments.front().screened && screened->total->nc == full->total->nc);
    }
    // A 4 m miss is outside the hard body, yet within one position standard deviation.
    auto near = b;
    for (auto& point : near)
        point.state.position_m[2] += 4.;
    const auto close = study(a, near, 12., .001);
    const auto direct = study(a, near, 0., .001);
    CHECK(direct && direct->total && std::abs(direct->total->nc - .000227560225203123) < 1.e-10);
    CHECK(close && close->total && direct && direct->total && !close->segments.front().screened &&
          close->total->nc == direct->total->nc);
    // The largest component (130 m) is smaller than the padded radial
    // cutoff (3 + 24 sqrt(54) m). The Euclidean separation exceeds it.
    auto diagonal = a;
    for (auto& point : diagonal) {
        point.state.position_m[0] += 130.;
        point.state.position_m[2] += 130.;
    }
    const auto far = study(a, diagonal, 12., .001);
    CHECK(far && far->total && !far->unavailable && far->segments.front().screened);
    CHECK(far && far->evaluated.empty() && far->omitted.size() == 1 &&
          !far->quality.omitted_upper && !far->quality.numerical && !far->quality.converged);
    // The same geometry shifted along a transverse axis is genuinely remote.
    for (auto& point : b)
        point.state.position_m[2] += 1000.;
    const auto remote = study(a, b, 12., .001);
    CHECK(remote && remote->total && !remote->unavailable && remote->segments.front().screened);
    b[0].state.velocity_mps[0] = std::numeric_limits<double>::quiet_NaN();
    const auto invalid = study(a, b, 12., .001);
    CHECK(invalid && !invalid->total && invalid->unavailable == 1 &&
          !invalid->segments.front().screened);
}

/// @brief Check that a short off-knot encounter survives orbital time-window selection.
void orbital() {
    for (double variance : {1.e-4, .5}) {
        std::array<Sample, 5> a{}, b{};
        for (int i = 0; i < 5; ++i) {
            a[i] = knot(i, 0., 0.);
            a[i].state.velocity_mps[1] = 7500.;
            a[i].state.position_m[1] = 7500. * (i - 2.25);
            a[i].velocity = Velocity{};
            for (unsigned k = 0; k < 3; ++k)
                a[i].velocity->marginal_m2ps2[k][k] = variance;
            b[i] = a[i];
            b[i].state.velocity_mps[1] *= -1.;
            b[i].state.position_m[1] *= -1.;
        }
        auto options = settings;
        options.orbital = Orbital{};
        options.single_entry_per_passage = true;
        auto result =
            evaluate({1, frame, a}, {2, frame, b}, {1.}, encounter::Independent{}, options);
        CHECK(result && result->total && result->passages.size() == 1);
        CHECK(result && result->segments[0].screened && !result->segments[2].screened);
        CHECK(result && !result->omitted.empty() && !result->quality.omitted_upper &&
              !result->quality.numerical && result->evaluated.size() == 1);
        if (result && !result->evaluated.empty()) {
            const auto& piece = result->evaluated.front();
            CHECK(piece.origin == result->segments[2].begin && piece.begin_s > 0. &&
                  piece.end_s < 1.);
            CHECK(piece.begin_s == result->segments[2].history->samples.front().time_s &&
                  piece.end_s == result->segments[2].history->samples.back().time_s);
        }
        CHECK(result && result->total && result->total->nc > .25 && result->total->nc < .5);
        CHECK(result && result->interpolation &&
              result->interpolation->minimum_nc <= result->total->nc &&
              result->interpolation->maximum_nc >= result->total->nc);
        options.orbital->tail_sigma = -1.;
        CHECK(!evaluate({1, frame, a}, {2, frame, b}, {1.}, encounter::Independent{}, options));
    }
}
/// @brief Evaluate the two pinned high-speed LEO input files with no external runtime.
/// @param primary Path of the primary OEM.
/// @param secondary Path of the secondary OEM.
/// @param refined Widen the screened window and tighten the temporal and angular mesh controls.
/// @return Nonzero on parsing, integration or published comparison failure.
int reference(const char* primary, const char* secondary, bool refined) {
    auto parse = [](const char* path) {
        std::ifstream file(path);
        const std::string text{std::istreambuf_iterator<char>(file), {}};
        auto product = io::parse_provider_oem_kvn(text);
        if (!product) std::cerr << product.error().line << " " << product.error().reason << "\n";
        return product;
    };
    auto a = parse(primary), b = parse(secondary);
    if (!a || !b) return 2;
    using namespace std::chrono;
    const std::array offsets{io::Offset{2022y / January / 1, 37s}};
    const io::OffsetTable table{offsets, 2023y / January / 1};
    auto options = settings;
    options.integration.probability = rates::Probability::count_only;
    options.integration.max_step_s = .1;
    options.integration.surface.max_order = 128;
    options.integration.max_nodes = 200000000;
    options.integration.max_samples = 65537;
    options.integration.max_refinements = 16;
    options.max_intervals = 10000;
    options.orbital = Orbital{};
    options.single_entry_per_passage = true;
    if (refined) {
        options.integration.relative_tolerance = 1.e-8;
        options.integration.surface.relative_tolerance = 1.e-8;
        options.integration.max_step_s = .05;
        options.orbital->tail_sigma = 18.;
    }
    auto result = evaluate(*a, *b, table, {20.}, encounter::Independent{}, options);
    if (!result) return 3;
    if (!result->total) {
        std::cerr << "unavailable " << result->unavailable << " of " << result->segments.size()
                  << "\n";
        std::size_t shown = 0;
        for (std::size_t i = 0; i < result->segments.size() && shown < 10; ++i) {
            const auto& s = result->segments[i];
            if (!s.history) {
                ++shown;
                std::cerr << i << " status " << static_cast<int>(s.status) << " rate error "
                          << (s.fault ? static_cast<int>(*s.fault) : -1) << "\n";
            }
        }
        return 4;
    }
    std::cout << std::setprecision(17) << result->total->nc << ' '
              << result->pc_independent.value_or(-1.) << ' ' << result->pc_lower.value_or(-1.)
              << ' ';
    if (result->interpolation)
        std::cout << result->interpolation->minimum_nc << ' ' << result->interpolation->maximum_nc
                  << ' ' << result->interpolation->uncertainty;
    std::cout << '\n';
    return 0;
}
/// @brief Check malformed identity, timeline, options, frame and budget handling.
void invalid() {
    const std::array a{knot(-1, 0, 0), knot(1, 0, 0)};
    const std::array b{knot(-1, -1, 1), knot(0, 0, 1), knot(1, 1, 1)};
    const auto window = *TcaWindow::between(time_at(-1), time_at(1));
    const Track first{1, frame, a};
    CHECK(!evaluate(first, first, window, {1.}, encounter::Independent{}, settings));
    CHECK(!evaluate(first, {2, encounter::Frame::eme2000, b}, window, {1.},
                    encounter::Independent{}, settings));
    CHECK(!run(a, b, TcaWindow::point(time_at(0))));
    CHECK(!run(a, std::array{b[1], b[1]}, window));
    CHECK(!run(a, b, window, {}));
    auto options = settings;
    options.max_intervals = 1;
    const auto limit = run(a, b, window, options);
    CHECK(!limit && limit.error() == Error::interval_limit);
    const auto huge = run(a, b,
                          *TcaWindow::between({std::numeric_limits<std::int64_t>::min()},
                                              {std::numeric_limits<std::int64_t>::max()}));
    CHECK(huge && !huge->total && huge->unavailable == 2);
}
} // namespace

/**
 * @brief Run sampled-ephemeris flux studies.
 * @param argc Argument count including the executable.
 * @param argv Optional reference selector and two paths.
 * @return Nonzero if any check fails.
 */
int main(int argc, char** argv) {
    static_assert(status_name(Status::missing_both) == "missing_both" &&
                  status_name(Status::integrated) == "integrated" &&
                  status_name(Status::unexpected_velocity_covariance) ==
                      "unexpected_velocity_covariance");
    if (argc == 4 &&
        (std::string_view(argv[1]) == "--reference" || std::string_view(argv[1]) == "--refined"))
        return reference(argv[2], argv[3], std::string_view(argv[1]) == "--refined");
    if (argc == 2 && std::string_view(argv[1]) == "--crossing") {
        crossing_covariance(true);
        return failures != 0;
    }
    if (argc != 1) return 2;
    merged();
    gaps();
    contraction();
    model_selection();
    position_ledger();
    repeated();
    ballistic();
    balance();
    coupled();
    full_state();
    products();
    orbital();
    search_covariance();
    crossing_covariance();
    orbital_stencil();
    invalid();
    return finish();
}
