/**
 * @file transition.cpp
 * @brief Check one-sided trajectory limits against independent geometry and occupancy bounds.
 * @author Watson
 */
#include "reporting/subcase.hpp"
#include "orbital_controls.hpp"
#include <conjkit/io/ephemeris_pc.hpp>
#include <conjkit/orbital_rescreen.hpp>
#include <cstdio>
#include <numbers>
#include <limits>
namespace {
using namespace orbital_test;
/// @brief Attach independent position and velocity errors to every endpoint.
/// @param s Block of measured states.
/// @param variance Isotropic position variance in square meters.
void uncertainty(io::Segment& s, double variance) {
    for (const auto& sample : s.samples) {
        Covariance6 p{};
        for (unsigned i = 0; i < 3; ++i) {
            p[i][i] = variance;
            p[i + 3][i + 3] = 5e-9;
        }
        s.covariances.push_back({sample.epoch, s.frame, p});
    }
}
/// @brief An abrupt distribution reset cannot represent a continuous population.
/// @param compatible Preserve the secondary position variance across the impulse.
void covariance(bool compatible) {
    auto a = block(0, 2, 1,
                   [](double t) { return io::State{{7000000., 7500. * t, 0.}, {0., 7500., 0.}}; });
    auto b = block(0, 1, 1, [](double t) {
        return io::State{{7000010., 7500. * t, .0001 * (1. - t)}, {0., 7500., -.0001}};
    });
    auto c = block(1, 2, 1,
                   [](double t) { return io::State{{7000010., 7500. * t, 0.}, {0., 7500., 0.}}; });
    uncertainty(a, .125);
    uncertainty(b, compatible ? 99.875 : .125);
    uncertainty(c, 99.875);
    const auto one = product("A", {a}), two = product("B", {b, c});
    const std::array times{at(1s)};
    const std::array sources{trajectory::Source{one, 10, 1, {}, exact, bounds_id},
                             trajectory::Source{two, 20, 1, {}, exact, bounds_id, times}};
    const auto l = trajectory::normalize(sources, table, {at(0s), at(2s), io::Frame::gcrf, 1s});
    CHECK(l.has_value());
    if (!l) return;
    const auto result =
        ephemeris_pc::evaluate(*l, {1.}, encounter::Independent{},
                               {.max_spacing = 1s, .integration = {.max_step_s = .25}});
    CHECK(result && result->segments.size() == 2);
    if (!result) return;
    constexpr double pi = std::numbers::pi;
    const auto density = [](double d, double v) {
        return std::exp(-d * d / (2 * v)) / std::pow(2 * pi * v, 1.5);
    };
    const double lower = 4 * pi / 3 * (density(11., 100.) - density(9., .25));
    std::printf("compatible=%d count=%.15g total=%d segments=%zu lower_reset=%.15g\n", compatible,
                result->covered_nc, int(bool(result->total)), result->segments.size(), lower);
    CHECK(lower > 1.45234e-4 && lower < 1.45235e-4);
    if (compatible) {
        CHECK(result->total && !result->unavailable && std::isfinite(result->total->nc) &&
              result->total->nc > 0);
    } else {
        CHECK(!result->total && result->curve.empty() && result->passages.empty());
        CHECK(result->segments[0].history && result->segments[1].history);
        CHECK(result->segments[1].joins.size() == 1 &&
              result->segments[1].joins.front().object == 20 &&
              result->segments[1].joins.front().status ==
                  trajectory::Continuity::incompatible_position_covariance);
    }
}
/// @brief Check a four-meter instantaneous jump and a physical velocity change.
/// @param jump Artificial position offset in meters.
/// @param dv Analytic velocity change in meters per second.
/// @param extra Include an unrelated split before the visit.
void position(double jump, double dv = 1. / 1024., bool extra = false) {
    const auto first = [](double t) { return io::State{{t - 5., 0., 0.}, {1., 0., 0.}}; };
    const auto last = [=](double t) {
        return io::State{{t - 5. + jump + (t - 3.) * dv, 0., 0.}, {1. + dv, 0., 0.}};
    };
    const auto a = product("A", {block(0, 3, 3, first), block(3, 6, 3, last)}),
               b = product("B", {block(0, 6, extra ? 1 : 3, zero)});
    const std::array times{at(3s)};
    const std::array sources{trajectory::Source{a, 10, 2, {}, exact, bounds_id, times},
                             trajectory::Source{b, 20, 1, {}, exact, bounds_id}};
    const trajectory::Request request{at(0s), at(6s), io::Frame::gcrf, 6s};
    const auto l = trajectory::normalize(sources, table, request);
    // The error of a rejected join names the object, the boundary and the size of the break.
    if (jump != 0.)
        CHECK(!l && l.error() == trajectory::Error::position_discontinuity &&
              l.error().reason == trajectory::Error::position_discontinuity &&
              l.error().object == 10 && l.error().epoch == at(3s) && l.error().residual == jump &&
              l.error().allowance < jump);
    CHECK(bool(l) == (jump == 0.));
    if (!l) return;
    const auto baseline = pair(polynomial("A", first), b);
    const schedule::Sweep sphere{screen::Sphere{.125}, screen::Sphere{.125}};
    const std::vector<std::optional<schedule::Sweep>> shapes(baseline.edges().size() - 1, sphere);
    const orbital_fleet::Plan plan{baseline, shapes, volume_id, {1e-6, 40, 8191}, 10};
    using namespace rescreen;
    manifest::Run run{at(0s), at(300s), {}};
    for (unsigned k = 1; k <= static_cast<unsigned>(manifest::Kind::policy); ++k)
        run.inputs.push_back({static_cast<manifest::Kind>(k), k, 0, at(0s), at(0s), at(240s),
                              digest::sha256(std::to_string(k))});
    const std::array others{std::uint64_t{20}};
    const std::array requested{RequiredTrajectory{1, Role::candidate, {}, l->identity()}};
    const std::array supplied{Replacement{1, *l}};
    const auto result = bounded(plan, {baseline.identity(), others, requested}, supplied, run);
    CHECK(result.has_value());
    if (!result) return;
    const auto& s = result->scenarios.at(0);
    const auto removed = std::ranges::count(s.changes, VisitChange::removed, &VisitDelta::change);
    std::printf("jump_m=%g complete=%d removed=%ld visits=%zu\n", jump, result->complete(),
                long(removed), s.study.pairs.at(0).detail.visits.size());
    CHECK(!removed);
    CHECK(result->complete() && s.changes.size() == 1 &&
          s.changes[0].change == (dv != 0. ? VisitChange::shifted : VisitChange::repeated));
    const auto& detail = s.study.pairs.at(0).detail;
    CHECK(detail.visits.size() == 1 && detail.visits.front().confirmed);
    const double truth = dv != 0. ? 3. + 2048. / 1025. : 5.;
    CHECK(std::ranges::any_of(detail.cells, [&](const auto& cell) {
        const auto t = (l->edges()[cell.slab].tai_ns - at(0s).tai_ns) * 1.e-9;
        const auto h = (l->edges()[cell.slab + 1].tai_ns - l->edges()[cell.slab].tai_ns) * 1.e-9;
        return cell.trend == screen::RangeTrend::possible_stationary &&
               cell.occupancy == screen::Occupancy::inside &&
               t + h * cell.begin_fraction <= truth && truth <= t + h * cell.end_fraction;
    }));
}
/// @brief Verify inclusive representation budgets even at the clip edge and after unrelated splits.
void limits() {
    using namespace trajectory;
    constexpr double allowance = 0x1p-18;
    const std::array times{at(3s)};
    const auto b = product("B", {block(0, 6, 1, zero)});
    for (double displacement :
         {std::nextafter(allowance, 0.), allowance, std::nextafter(allowance, 1.)}) {
        auto a = product("A", {block(0, 3, 3, zero), block(3, 6, 3, zero)});
        a.segments.back().samples.front().state.position_m[1] = displacement;
        const std::array sources{
            trajectory::Source{
                a, 10, 1, {}, schedule::ErrorBounds{allowance * .5, 0.}, bounds_id, times},
            trajectory::Source{b, 20, 1, {}, exact, bounds_id}};
        for (auto [begin, end] : {std::pair{0s, 6s}, std::pair{0s, 3s}, std::pair{3s, 6s}}) {
            Request req{at(begin), at(end), io::Frame::gcrf, 6s};
            req.splits.push_back(at(begin + 500ms));
            for (auto n : {1u, 2u}) {
                const auto result = normalize(std::span{sources}.first(n), table, req);
                if (displacement <= allowance)
                    CHECK(result.has_value());
                else
                    CHECK(!result && result.error() == Error::position_discontinuity);
            }
        }
    }
}
/// @brief Detect excesses smaller than the rounding unit of the reported Euclidean norm.
void exact_limits() {
    using namespace trajectory;
    constexpr double allowance = 0x1p-18;
    auto a = product("A", {block(0, 1, 1, zero), block(1, 2, 1, zero)});
    auto& left = a.segments.front().samples.back().state;
    auto& right = a.segments.back().samples.front().state;
    Boundary edge{at(1s), BoundaryKind::impulse, io::Frame::gcrf};
    const std::array sources{trajectory::Source{a,
                                                10,
                                                1,
                                                {},
                                                schedule::ErrorBounds{allowance * .5, 0.},
                                                bounds_id,
                                                {},
                                                std::span{&edge, 1}}};
    const auto run = [&] {
        return normalize(sources, table, {at(0s), at(2s), io::Frame::gcrf, 1s});
    };
    // Both displacements round to the allowance, but only one lies within it.
    right.position_m[0] = allowance;
    left.position_m[0] = 0x1p-72;
    CHECK(run());
    left.position_m[0] = -0x1p-72;
    CHECK(run() == std::unexpected(Error::position_discontinuity));
    left.position_m[0] = 0.;
    right.position_m[1] = 0x1p-55;
    CHECK(run() == std::unexpected(Error::position_discontinuity));
    right.position_m[1] = std::numeric_limits<double>::denorm_min();
    CHECK(run() == std::unexpected(Error::position_discontinuity));
    right.position_m[1] = 0.;
    edge.delta_mps = Vec3{1., 0., 0.};
    right.velocity_m_s[0] = 1.;
    CHECK(run());
    left.velocity_m_s[0] = -0x1p-54;
    CHECK(run() == std::unexpected(Error::velocity_discontinuity));
    edge.velocity_error_mps = 0x1p-54;
    CHECK(run());
    edge.velocity_error_mps = std::nextafter(0x1p-54, 0.);
    CHECK(run() == std::unexpected(Error::velocity_discontinuity));
}

/// @brief Check exact two-by-two principal minors and one-sided residuals through a noise mapping.
void exact_covariance() {
    using namespace trajectory;
    Boundary edge{at(1s), BoundaryKind::impulse, io::Frame::gcrf};
    edge.before = edge.after = 9;
    io::Matrix6 left{}, right{};
    for (unsigned i = 0; i < 6; ++i)
        left[i][i] = right[i][i] = 2.;
    const auto run = [&] { return assess_transition(10, edge, left, right); };
    left[0][1] = left[1][0] = -0x1p-54;
    right[0][1] = right[1][0] = 1.;
    edge.allowance.position_m2 = 1.;
    CHECK(run().status == Continuity::incompatible_position_covariance);
    CHECK(run().residual.position_m2 == std::nextafter(1., 2.));
    edge.allowance.position_m2 = std::nextafter(1., 2.);
    CHECK(run().compatible());
    edge.allowance.position_m2 = 0.;
    for (const double scale : {0x1p-800, 2., 0x1p800}) {
        left[0][0] = left[1][1] = left[0][1] = left[1][0] = scale;
        right = left;
        CHECK(run().compatible());
        left[0][1] = left[1][0] = std::nextafter(scale, std::numeric_limits<double>::infinity());
        right = left;
        CHECK(run().status == Continuity::invalid_joint);
    }
    left = {};
    left[3][3] = 1.;
    right = left;
    auto& jump = edge.jump.emplace();
    for (unsigned i = 0; i < 6; ++i)
        jump.jacobian[i][i] = 1.;
    jump.cross.emplace();
    jump.mapping[3][0] = 1.;
    jump.noise[0][0] = 0x1p-54;
    // The actual prediction is 1+2^-54. Comparing a rounded prediction against 1 hides the excess.
    CHECK(run().status == Continuity::incompatible_covariance);
    CHECK(run().residual.velocity_m2ps2 == 0x1p-54);
    edge.allowance.velocity_m2ps2 = 0x1p-54;
    CHECK(run().status == Continuity::verified);
    edge.allowance.velocity_m2ps2 = 0.;
    jump.mapping[3][0] = .5;
    jump.noise[0][0] = std::numeric_limits<double>::denorm_min();
    CHECK(run().status == Continuity::incompatible_covariance);
    CHECK(run().residual.velocity_m2ps2 == std::numeric_limits<double>::denorm_min());
    jump.mapping[3][0] = 0.;
    jump.noise[0][0] = 1.;
    (*jump.cross)[3][0] = 1.;
    CHECK(run().status == Continuity::verified);
    (*jump.cross)[3][0] = std::nextafter(1., 2.);
    CHECK(run().status == Continuity::invalid_joint);
}

/// @brief Reject indefinite marginal and joint inputs even when each two-axis check passes.
void higher_order_covariance() {
    using namespace trajectory;
    Boundary edge{at(1s), BoundaryKind::impulse, io::Frame::gcrf};
    edge.before = edge.after = 3;
    io::Matrix6 m{};
    const auto run = [&] { return assess_transition(10, edge, m, m); };
    // An equicorrelation matrix has one eigenvalue 1+(n-1)r and n-1 copies of 1-r.
    // A single decrease below the singular case gives negative variance along (1,...,1).
    for (const double scale : {0x1p-900, 1., 0x1p900}) {
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j)
                m[i][j] = (i == j ? scale : -.5 * scale);
        CHECK(run().status == Continuity::compatible);
        m[0][2] = m[2][0] = std::nextafter(-.5 * scale, -scale);
        CHECK(run().status == Continuity::invalid_joint);
        m[0][2] = m[2][0] = std::nextafter(-.5 * scale, 0.);
        CHECK(run().status == Continuity::compatible);
    }
    // A zero Schur pivot requires a zero row, including off-diagonal residuals.
    m = {};
    m[0][0] = m[1][1] = m[2][2] = m[0][1] = m[1][0] = 1.;
    m[0][2] = m[2][0] = m[1][2] = m[2][1] = .25;
    CHECK(run().compatible());
    m[1][2] = m[2][1] = std::nextafter(.25, 1.);
    CHECK(run().status == Continuity::invalid_joint);
    // Null execution sensitivity does not waive validation of the full joint matrix.
    auto& model = edge.jump.emplace();
    auto& cross = model.cross.emplace();
    for (unsigned i = 0; i < 6; ++i) {
        model.jacobian[i][i] = 1.;
        cross[i].fill(-.125);
        for (unsigned j = 0; j < 6; ++j)
            m[i][j] = i == j ? 1. : -.125;
    }
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            model.noise[i][j] = i == j ? 1. : -.125;
    CHECK(run().status == Continuity::verified);
    cross[5][2] = std::nextafter(-.125, -1.);
    CHECK(run().status == Continuity::invalid_joint);
    cross[5][2] = std::nextafter(-.125, 0.);
    CHECK(run().status == Continuity::verified);
    edge.jump.reset();
    for (int invalid : {-1, 42}) {
        edge.kind = static_cast<BoundaryKind>(invalid);
        CHECK(run().status == Continuity::invalid_joint);
    }
}

/// @brief A source segment cannot have two different conditioning histories at its ends.
void history_chain() {
    using namespace trajectory;
    auto a = product("A", {block(0, 1, 1, zero), block(1, 2, 1, zero), block(2, 3, 1, zero)});
    auto b = product("B", {block(0, 3, 1, zero)});
    for (auto& s : a.segments)
        uncertainty(s, 1.);
    uncertainty(b.segments.front(), 1.);
    std::array edges{Boundary{at(1s), BoundaryKind::impulse, io::Frame::gcrf},
                     Boundary{at(2s), BoundaryKind::impulse, io::Frame::gcrf}};
    edges[0].before = edges[0].after = 71;
    const std::array sources{trajectory::Source{a, 10, 1, {}, exact, bounds_id, {}, edges},
                             trajectory::Source{b, 20, 1, {}, exact, bounds_id}};
    const auto supported = edges[1].kind;
    edges[1].kind = static_cast<BoundaryKind>(-1);
    CHECK(normalize(sources, table, {at(0s), at(3s), io::Frame::gcrf, 1s}) ==
          std::unexpected(Error::invalid_boundary));
    edges[1].kind = supported;
    for (auto id : {71u, 72u}) {
        edges[1].before = edges[1].after = id;
        const auto l = normalize(sources, table, {at(0s), at(3s), io::Frame::gcrf, 1s});
        CHECK(l && l->tracks()[0].transitions.size() == 2);
        if (!l) continue;
        const auto result =
            ephemeris_pc::evaluate(*l, {1.}, encounter::Independent{},
                                   {.max_spacing = 1s, .integration = {.max_step_s = .25}});
        CHECK(result && result->transitions.size() == 2 && result->segments.size() == 3);
        if (!result) continue;
        const auto& last = result->transitions.back();
        CHECK(last.object == 10 && last.epoch == at(2s));
        CHECK(last.status == (id == 71 ? Continuity::compatible : Continuity::different_history));
        CHECK(bool(result->total) == (id == 71));
        CHECK(result->unavailable == 0);
    }
}

/// @brief Exercise exact covariance identities, conditioning, and malformed cross information.
void jump_matrix() {
    using namespace trajectory;
    Boundary edge{at(1s), BoundaryKind::impulse, io::Frame::gcrf};
    edge.before = edge.after = 1;
    auto& model = edge.jump.emplace();
    for (unsigned k = 0; k < 6; ++k)
        model.jacobian[k][k] = 1.;
    model.mapping[3][0] = 1.;
    model.noise[0][0] = 1.;
    io::Matrix6 a{}, b{};
    a[0][0] = b[0][0] = 4.;
    a[3][3] = 1.;
    b[3][3] = 2.5;
    b[0][3] = b[3][0] = 1.;
    const auto run = [&] { return assess_transition(10, edge, a, b); };
    CHECK(run().status == Continuity::missing_cross);
    auto& cross = model.cross.emplace();
    CHECK(run().status == Continuity::incompatible_covariance);
    cross[0][0] = 1.;
    cross[3][0] = .25;
    CHECK(run().status == Continuity::verified && run().residual.velocity_m2ps2 == 0.);
    // Exact powers of two exercise three independent SI tolerances at once.
    const auto clean = b;
    edge.allowance = {0x1p-16, 0x1p-20, 0x1p-24};
    b[0][0] += edge.allowance.position_m2;
    b[0][3] = b[3][0] += edge.allowance.cross_m2ps;
    b[3][3] += edge.allowance.velocity_m2ps2;
    const auto exact = run();
    CHECK(exact.status == Continuity::verified);
    CHECK(exact.residual.position_m2 == exact.allowance.position_m2 &&
          exact.residual.cross_m2ps == exact.allowance.cross_m2ps &&
          exact.residual.velocity_m2ps2 == exact.allowance.velocity_m2ps2);
    for (auto field :
         {&Precision::position_m2, &Precision::cross_m2ps, &Precision::velocity_m2ps2}) {
        edge.allowance.*field = std::nextafter(exact.allowance.*field, 0.);
        CHECK(run().status == (field == &Precision::position_m2
                                   ? Continuity::incompatible_position_covariance
                                   : Continuity::incompatible_covariance));
        edge.allowance = exact.allowance;
    }
    edge.allowance = {};
    b = clean;
    b[0][0] = 5.;
    CHECK(run().status == Continuity::incompatible_position_covariance);
    b[0][0] = 4.;
    cross[0][0] = 3.;
    CHECK(run().status == Continuity::invalid_joint);
    cross[0][0] = 1.;
    edge.after = 2;
    CHECK(run().status == Continuity::different_history);
    edge.after = 1;
    edge.stochastic_epoch = true;
    CHECK(run().status == Continuity::missing_model);
}
/// @brief Keep independent sides available through resets, missing support and modeled burn edges.
void conditioning() {
    using namespace trajectory;
    const auto path = [](double t) { return io::State{{t - 5., 0., 0.}, {1., 0., 0.}}; };
    auto a = product("A", {block(0, 3, 3, path), block(3, 6, 3, path)});
    auto b = product("B", {block(0, 6, 3, zero)});
    for (auto* s : {&a.segments[0], &a.segments[1], &b.segments[0]})
        uncertainty(*s, 1.);
    Boundary edge{at(3s), BoundaryKind::smooth, io::Frame::gcrf};
    edge.before = edge.after = 1;
    const std::array sources{
        trajectory::Source{a, 10, 1, {}, exact, bounds_id, {}, std::span{&edge, 1}},
        trajectory::Source{b, 20, 1, {}, exact, bounds_id}};
    const auto resolve = [&] {
        return normalize(sources, table, {at(0s), at(6s), io::Frame::gcrf, 3s});
    };
    const ephemeris_pc::Options opts{.max_spacing = 3s, .integration = {.max_step_s = .25}};
    const auto verify = [&](Continuity status, bool eligible) {
        const auto ledger = resolve();
        CHECK(ledger.has_value());
        if (!ledger) return;
        const auto result = ephemeris_pc::evaluate(*ledger, {1.}, encounter::Independent{}, opts);
        CHECK(result && result->transitions.size() == 1 &&
              result->transitions[0].status == status && bool(result->total) == eligible);
        if (result && !eligible)
            CHECK(result->curve.empty() && !result->pc_lower && !result->pc_independent);
    };
    verify(Continuity::compatible, true);
    edge.kind = BoundaryKind::finite_burn;
    // The later OEM segment supplies the complete accelerating path, with no impulse.
    a.segments[1].samples.back().state = {{2., 0., 0.}, {1. + 2. / 3., 0., 0.}};
    verify(Continuity::compatible, true);
    a.segments[1].samples.back().state = path(6.);
    edge.kind = BoundaryKind::impulse;
    edge.delta_mps = Vec3{.125, 0., 0.};
    CHECK(resolve() == std::unexpected(Error::velocity_discontinuity));
    edge.delta_mps = Vec3{};
    edge.frame = io::Frame::eme2000;
    CHECK(resolve() == std::unexpected(Error::invalid_boundary));
    edge.frame = io::Frame::gcrf;
    edge.epoch = at(3s + 1ns);
    CHECK(resolve() == std::unexpected(Error::invalid_boundary));
    edge.epoch = at(3s);
    edge.after = 2;
    verify(Continuity::different_history, false);
    edge.delta_mps.reset();
    edge.kind = BoundaryKind::estimate_reset;
    std::get<conjkit::Covariance6>(a.segments[1].covariances.front().matrix_si)[0][0] = 1.25;
    verify(Continuity::different_history, false);
    CHECK(!ephemeris_pc::evaluate(a, b, table, {1.}, encounter::Independent{}, opts));
    edge.after = 1;
    edge.kind = BoundaryKind::gap;
    verify(Continuity::gap, false);
    edge.kind = BoundaryKind::impulse;
    a.segments[1].covariances.clear();
    verify(Continuity::missing_covariance, false);
}
} // namespace
/// @brief Run both physical fixtures and their valid controls.
/// @return Nonzero for any incorrect boundary, joint model or aggregate.
int main() {
    subcase("f1.covariance", [] {
        higher_order_covariance();
        exact_covariance();
        covariance(true);
        covariance(false);
    });
    subcase("f1.conditioning", [] {
        history_chain();
        conditioning();
    });
    subcase("f1.limits", [] {
        limits();
        exact_limits();
    });
    subcase("f1.jump_matrix", jump_matrix);
    subcase("f1.position", [] {
        for (bool extra : {false, true}) {
            position(0., 0., extra);
            position(0., 1. / 1024., extra);
        }
        position(4.);
    });
    return finish();
}
