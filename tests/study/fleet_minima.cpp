/**
 * @file fleet_minima.cpp
 * @brief Verify all nominal minima, including repeated encounters within one screening visit.
 * @author Watson
 */
#include "reporting/check.hpp"
#include "study/local_minima.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <initializer_list>
#include <utility>

namespace {
using namespace conjkit;
using namespace std::chrono_literals;
namespace tr = trajectory;
using pair_screen::minima;

/// @brief Large epoch to expose absolute floating-point time truncation.
/// @param t Offset in integer seconds.
/// @return Time in TAI.
constexpr Instant at(int t) {
    return {1'800'000'000'012'345'678LL + t * 1'000'000'000LL};
}

/// @brief Use two parallel inertial trajectories separated by 30 m along X and arbitrary Z.
/// @param samples Epoch offset, relative Z displacement and relative Z speed in SI.
/// @param profile Hermite or linear chords.
/// @param covariance Provide both Cartesian covariances on the first and last epochs.
/// @param spacing Maximum permitted state interval.
/// @return Frozen pair on the requested time grid.
tr::Ledger path(std::initializer_list<std::array<int, 3>> samples,
                tr::Profile profile = tr::Profile::cubic, bool covariance = true,
                std::chrono::seconds spacing = 10s) {
    tr::NativeProduct a, b;
    a.object_id = "a";
    b.object_id = "b";
    for (auto* object : {&a, &b}) {
        auto& segment = object->segments.emplace_back();
        segment.frame = ReferenceFrame::gcrf;
        segment.profile = profile;
        const bool second = object == &b;
        for (const auto& [t, z, v] : samples)
            segment.samples.push_back(
                {at(t),
                 {{7.e6 + (second ? 30. : 0.), 7500. * t, second ? double(z) : 0.},
                  {0., 7500., second ? double(v) : 0.}}});
        if (covariance)
            for (int t : {(*samples.begin())[0], (samples.end() - 1)->at(0)}) {
                Covariance6 cov{};
                for (unsigned k = 0; k < 6; ++k)
                    cov[k][k] = 7.5 + t;
                segment.covariances.push_back({at(t), segment.frame, cov});
            }
    }
    const auto identity = digest::sha256("nominal test path");
    const std::array sources{tr::NativeSource{a, 1, 1, {}, MotionBounds{0., 0.}, identity},
                             tr::NativeSource{b, 2, 1, {}, MotionBounds{0., 0.}, identity}};
    return tr::normalize(sources, {at(0), at(10), ReferenceFrame::gcrf, spacing}).value();
}
} // namespace

/// @brief Check analytic polynomials with known range minima and probability.
/// @return Zero for complete agreement.
int main() {
    pair_screen::Request request{
        {200.}, HardBodyRadius{2.}, HardBodyRadius{3.}, pair_screen::Method::disk, true};
    // z=(t-2)(t-5)(t-8) has five stationary points of squared distance, all within one visit.
    const auto cubic = path({{0, -80, 66}, {10, 80, 66}});
    // Even when the sum is positive, both individual radii must be valid and the
    // screening sphere must enclose the combined hard body.
    for (const auto& [a, b] : {std::pair{-1., 6.}, {5., 0.}, {100., 101.}}) {
        auto bad = request;
        bad.primary = HardBodyRadius{a};
        bad.secondary = HardBodyRadius{b};
        const auto rejected = pair_screen::evaluate(cubic, bad);
        CHECK(!rejected &&
              rejected.error() == pair_screen::Failure{pair_screen::Error::invalid_radius});
        const auto local = minima(cubic, bad);
        CHECK(local.events.empty() && local.gaps.size() == 1 &&
              local.gaps.front().reason == pair_screen::Reason::invalid_input);
    }
    const auto result = minima(cubic, request);
    CHECK(result.gaps.empty() && result.events.size() == 3);
    for (unsigned i = 0; i < result.events.size(); ++i) {
        const auto& e = result.events[i];
        CHECK(e.tca == at(2 + 3 * i) && e.miss_m == 30.);
        CHECK(e.speed_mps == (i == 1 ? 9. : 18.));
        CHECK(e.states[1].position_m[0] == 7000030. &&
              e.states[1].velocity_mps[2] == (i == 1 ? -9. : 18.));
        CHECK(e.covariances[0] && e.covariances[1] &&
              std::get<Covariance6>(*e.covariances[1])[4][4] == 9.5 + 3 * i);
        CHECK(e.pc && e.pc_reason == pair_screen::Reason::none && e.rtn_m[0] && e.rtn_m[1]);
        // The relative covariance is 25 I m² at the second pass. Noncentral chi-square CDF.
        if (i == 1) CHECK(e.pc && std::abs(*e.pc / 1.078640532611031e-7 - 1.) < 1.e-12);
    }
    // The same position evidence gives the same local Pc without velocity uncertainty.
    auto mixed = cubic.tracks()[1].arcs;
    auto& stencil = mixed.front().covariance;
    stencil.samples[0] = position_block(stencil.samples[0]);
    const auto partial = minima(cubic.edges(), cubic.tracks()[0].arcs, mixed, request);
    CHECK(partial.events.size() == result.events.size());
    for (unsigned i = 0; i < partial.events.size(); ++i) {
        const auto& e = partial.events[i];
        CHECK(e.pc == result.events[i].pc && e.covariances[0] && e.covariances[1] &&
              std::holds_alternative<Covariance6>(*e.covariances[0]) &&
              std::get<Covariance3>(*e.covariances[1])[1][1] == 9.5 + 3 * i);
    }
    // Preserve the full sample only at its own epoch, even if u rounds to 1 nearby.
    for (unsigned k : {0u, 1u}) {
        stencil = cubic.tracks()[1].arcs.front().covariance;
        stencil.samples[1 - k] = position_block(stencil.samples[1 - k]);
        encounter::Object body{{},
                               k ? stencil.end : stencil.begin,
                               encounter::Frame::gcrf,
                               encounter::Basis::inertial,
                               {}};
        CartesianCovariance exported;
        using pair_screen::detail::covariance;
        CHECK(covariance(2, mixed.front(), 0., body, &exported) == pair_screen::Reason::none &&
              exported == stencil.samples[k]);
        CHECK(covariance(2, mixed.front(), k ? -1.e-9 : 1.e-9, body, &exported) ==
                  pair_screen::Reason::none &&
              std::holds_alternative<Covariance3>(exported));
        std::get<Covariance6>(stencil.samples[k])[5][5] = -1.;
        CHECK(covariance(2, mixed.front(), k ? -1. : 1., body) ==
              pair_screen::Reason::invalid_covariance);
    }
    // The two hulls belong to different source intervals [0,10] and [2,8].
    // Corresponding control points are kilometers apart even at the 30 m pass.
    const auto short_path = path({{2, -3, 1}, {8, 3, 1}});
    const std::array slice{at(3), at(6)};
    const auto async = minima(slice, cubic.tracks()[0].arcs,
                              std::span{short_path.tracks()[1].arcs}.subspan(1, 1), request);
    CHECK(async.gaps.empty() && async.events.size() == 1 && async.events.front().tca == at(5) &&
          async.events.front().pc && async.events.front().miss_m == 30.);
    // A stationary inflection at 5 s in z=(t-5)^3+1 is not a minimum.
    const auto inflection = minima(path({{0, -124, 75}, {10, 126, 75}}), request);
    CHECK(inflection.gaps.empty() && inflection.events.size() == 1 &&
          inflection.events.front().tca == at(4));
    // z=(t-2)^2 gives a flat quartic range-squared minimum, without relative speed for Pc.
    const auto quartic = minima(path({{0, 4, -4}, {10, 64, 16}}), request);
    CHECK(quartic.gaps.empty() && quartic.events.size() == 1 &&
          quartic.events.front().tca == at(2) &&
          quartic.events.front().pc_reason == pair_screen::Reason::slow_encounter);
    auto limited = request;
    limited.refinement.max_nodes = 0;
    const auto incomplete = minima(cubic, limited);
    CHECK(incomplete.gaps.size() == 1 &&
          incomplete.gaps.front().reason == pair_screen::Reason::work_limit);
    const auto knot = path({{0, -5, 1}, {5, 0, 1}, {10, 5, 1}});
    request.sphere.radius_m = 30.;
    const auto tied = minima(knot.edges(), knot.tracks()[0].arcs, knot.tracks()[1].arcs, request);
    CHECK(tied.events.size() == 1 && tied.events.front().tca == at(5));
    const auto one = [&](unsigned owned) {
        return minima(knot.edges(), knot.tracks()[0].arcs, knot.tracks()[1].arcs, request, owned);
    };
    CHECK(one(0).events.empty() && one(1).events.size() == 1);
    // An invalid velocity variance leaves the position block unchanged. Only geometry survives.
    auto invalid = knot.tracks()[1].arcs;
    std::get<Covariance6>(invalid[1].covariance.samples[0])[5][5] = -1.;
    const auto bad = minima(knot.edges(), knot.tracks()[0].arcs, invalid, request);
    CHECK(bad.events.size() == 1 && !bad.events.front().pc &&
          bad.events.front().pc_reason == pair_screen::Reason::invalid_covariance &&
          bad.events.front().covariances[0] && !bad.events.front().covariances[1]);
    // A burn at 0 s on an unsplit primary arc does not affect a peer's 5 s knot.
    std::array sliced{cubic.tracks()[0].arcs.front(), cubic.tracks()[0].arcs.front()};
    for (auto& arc : sliced)
        arc.impulse_at_start = true;
    const auto postburn = minima(knot.edges(), sliced, knot.tracks()[1].arcs, request, 1);
    CHECK(postburn.events.size() == 1 && postburn.events.front().pc);
    auto burn = knot.tracks()[0].arcs;
    burn[1].impulse_at_start = true;
    const auto transition = minima(knot.edges(), burn, knot.tracks()[1].arcs, request, 1);
    CHECK(transition.events.size() == 1 && !transition.events.front().pc &&
          transition.events.front().pc_reason == pair_screen::Reason::trajectory_transition);
    request.sphere.radius_m = 29.;
    CHECK(minima(knot, request).pruned == 2 && minima(knot, request).events.empty());
    request.sphere.radius_m = 200.;
    for (const auto& ledger : {path({{0, 1, 1}, {10, 11, 1}}), path({{0, -11, 1}, {10, -1, 1}})}) {
        const auto monotone = minima(ledger, request);
        CHECK(monotone.gaps.empty() && monotone.events.empty());
    }
    // Sub-nanosecond TCA at t=1/3 s. Rounding it before interpolation would leave a 1 nm residual.
    const auto third = minima(path({{0, -1, 3}, {10, 29, 3}}), request);
    CHECK(third.events.size() == 1 && third.events.front().tca.tai_ns == at(0).tai_ns + 333333333 &&
          std::abs(third.events.front().position_m[2]) < 1.e-16);
    const auto start = minima(path({{0, 0, 1}, {10, 10, 1}}), request);
    CHECK(start.events.size() == 1 && start.events.front().tca == at(0));
    const auto end = minima(path({{0, -10, 1}, {10, 0, 1}}), request);
    CHECK(end.events.size() == 1 && end.events.front().tca == at(10));
    // A linear cusp is a geometric minimum without a unique encounter velocity.
    const auto cusp =
        minima(path({{0, 8, 0}, {5, 2, 0}, {10, 4, 0}}, tr::Profile::linear), request);
    CHECK(cusp.events.size() == 1 && cusp.events.front().tca == at(5) && !cusp.events.front().pc);
    const auto plateau = minima(path({{0, 1, 0}, {10, 1, 0}}), request);
    CHECK(plateau.events.empty() && plateau.gaps.size() == 1 &&
          plateau.gaps[0].reason == pair_screen::Reason::plateau);
    const auto gap =
        minima(path({{0, -2, 1}, {4, 2, 1}, {10, 8, 1}}, tr::Profile::cubic, false, 5s), request);
    CHECK(gap.gaps.size() == 1 && gap.gaps.front().reason == pair_screen::Reason::spacing_limit);
    CHECK(gap.events.size() == 1 && gap.events[0].tca == at(2) && !gap.events[0].pc &&
          gap.events[0].pc_reason == pair_screen::Reason::missing_covariance);
    return finish();
}
