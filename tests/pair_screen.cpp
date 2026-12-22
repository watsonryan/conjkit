/**
 * @file pair_screen.cpp
 * @brief Check two-track crossing brackets, physical contact and probability against analytic
 * paths.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/pair_analysis.hpp>
#include <conjkit/pair_screen.hpp>
#include <conjkit/trajectory_mc.hpp>
#include <cfenv>
#include <cmath>
#include <numeric>

namespace {
using namespace conjkit;
using namespace std::chrono_literals;
namespace ps = pair_screen;
namespace tr = trajectory;

/// @brief Noncentral chi-square CDF at 1 with 2 degrees of freedom and noncentrality 36.
/// @details Evaluated as a Poisson(18) mixture of gamma CDFs in 110-digit decimal.
constexpr double displaced_pc = 1.078640532611031e-7;

/// @brief Offset the sample times to expose loss of nanoseconds in absolute binary64 timestamps.
/// @param seconds Elapsed whole seconds.
/// @return TAI epoch on the fixture's time grid.
constexpr Instant at(int seconds) {
    return {1'800'000'000'034'567'890LL + 1'000'000'000LL * seconds};
}

/// @brief Perturb the source coverage and sampling while retaining an analytic solution.
struct Setup {
    double center{5.};                       ///< Time of the unconstrained minimum in seconds.
    double speed{100.};                      ///< Relative speed along Z in m/s.
    std::chrono::seconds spacing{10};        ///< Maximum source sample spacing.
    tr::Profile profile{tr::Profile::cubic}; ///< Interpolation rule for both tracks.
    bool invalid{};                   ///< Corrupt the velocity block of the secondary's covariance.
    std::array<int, 2> first{0, 10};  ///< Primary covariance epochs in seconds.
    std::array<int, 2> second{0, 10}; ///< Secondary covariance epochs in seconds.
    bool deterministic_z{}; ///< Zero variance along the relative velocity axis on the primary.
};

/// @brief Build two tracks with relative position (miss, 0, speed(t - center)) in meters.
/// @param miss Fixed displacement along X in meters.
/// @param setup Motion and source stencils.
/// @return Normalized tracks with unequal source grids and separate covariance stencils.
tr::Ledger tracks(double miss, Setup setup = {}) {
    tr::NativeProduct a, b;
    a.object_id = "A";
    b.object_id = "B";
    for (auto* body : {&a, &b}) {
        const bool second = body == &b;
        auto& arc = body->segments.emplace_back();
        arc.frame = ReferenceFrame::gcrf;
        arc.profile = setup.profile;
        for (int t : second ? std::vector{0, 3, 7, 10} : std::vector{0, 4, 10}) {
            const Vec3 p{7.e6 + (second ? miss : 0.), 7500. * t,
                         second ? setup.speed * (t - setup.center) : 0.};
            const Vec3 v{0., 7500., second ? setup.speed : 0.};
            arc.samples.push_back({at(t), {p, arc.profile == tr::Profile::linear ? Vec3{} : v}});
        }
        for (int t : second ? setup.second : setup.first) {
            Covariance6 cov{};
            for (unsigned k = 0; k < 3; ++k)
                cov[k][k] = 7.5 + t;
            if (setup.deterministic_z && !second) cov[2][2] = 0.;
            if (setup.invalid && second) cov[5][5] = -1.;
            arc.covariances.push_back({at(t), arc.frame, cov});
        }
    }
    const auto bounds = digest::sha256("exact straight tracks");
    const std::array pair{tr::NativeSource{a, 1, 1, {}, MotionBounds{0., 0.}, bounds},
                          tr::NativeSource{b, 2, 1, {}, MotionBounds{0., 0.}, bounds}};
    return tr::normalize(pair, {at(0), at(10), ReferenceFrame::gcrf, setup.spacing}).value();
}

/// @brief Check outward rounding and time resolution against a known crossing or minimum.
/// @param time Computed time bracket.
/// @param expected Analytic elapsed time in seconds.
void bracket(const std::optional<TcaWindow>& time, double expected) {
    CHECK(time);
    if (!time) return;
    const auto lo = time->earliest().tai_ns - at(0).tai_ns;
    const auto hi = time->latest().tai_ns - at(0).tai_ns;
    CHECK(lo <= expected * 1.e9 && expected * 1.e9 <= hi && hi - lo <= 2001);
}

/// @brief Check request construction before evaluation and exercise each intent.
/// @param ledger Analytic encounter with a 30 m miss.
void checked_analysis(const tr::Ledger& ledger) {
    using ps::Analysis;
    using enum ps::Method;
    constexpr ps::BodyRadii radii{{2.}, {3.}};
    constexpr encounter::Independent independent{};
    const auto geometry = Analysis::geometry({80.}).value().evaluate(ledger).value();
    CHECK(geometry.decision == ps::Decision::inside && !geometry.contact);
    CHECK(geometry.visits.at(0).pc_reason == ps::Reason::not_requested);
    const auto physical = Analysis::geometry({80.}, radii).value().evaluate(ledger).value();
    CHECK(physical.contact == ps::Decision::outside && physical.visits.at(0).clearance_m == 25.);
    const auto single = Analysis::single({80.}, radii, independent, disk).value();
    const auto visit = single.evaluate(ledger).value().visits.at(0);
    CHECK(visit.estimates.empty() && visit.pc &&
          std::abs(visit.pc->value / displaced_pc - 1.) < 1.e-12);
    const auto comparison =
        Analysis::comparison({80.}, radii, independent, std::array{foster, disk}).value();
    const auto compared = comparison.evaluate(ledger).value().visits.at(0);
    CHECK(!compared.pc && compared.estimates.size() == 2 &&
          compared.estimates[0].method == foster && compared.estimates[0].pc &&
          compared.estimates[1].method == disk && compared.estimates[1].pc == visit.pc);

    const auto invalid_radius = Analysis::geometry({0.});
    CHECK(!invalid_radius && invalid_radius.error() == ps::Error::invalid_radius);
    CHECK(!Analysis::geometry({80.}, ps::BodyRadii{{-1.}, {6.}}));
    CHECK(!Analysis::single({4.}, radii, independent, disk));
    CHECK(!Analysis::single({80.}, radii, independent, disk, {.minimum_speed_mps = 0.}));
    CHECK(!Analysis::comparison({80.}, radii, independent, {}));
    CHECK(!Analysis::comparison({80.}, radii, independent, std::array{foster, foster}));
}

/// @brief Retain every method in caller order, including visits without usable covariance or TCA.
/// @param ledger Analytic 30 m miss, relative variance 25 m² and 5 m combined radius.
/// @param request Single-method settings to extend to an ordered comparison.
void compare(const tr::Ledger& ledger, ps::Request request) {
    using enum ps::Method;
    request.methods = {foster, disk, principal_circle, elrod};
    const auto invalid = [&] {
        const auto result = ps::evaluate(ledger, request);
        CHECK(!result && result.error() == ps::Failure{ps::Error::invalid_input});
    };
    invalid(); // Both selectors were supplied.
    request.method.reset();
    const auto check_rows = [&](const tr::Ledger& source, pair_screen::Reason reason) {
        const auto result = ps::evaluate(source, request).value();
        const auto& visit = result.visits.at(0);
        CHECK(!visit.pc && visit.estimates.size() == request.methods.size());
        for (std::size_t i = 0; i < visit.estimates.size(); ++i) {
            const auto& row = visit.estimates[i];
            CHECK(row.method == request.methods.at(i) && row.reason == reason);
            if (reason == pair_screen::Reason::none)
                CHECK(row.pc && std::abs(row.pc->value / displaced_pc - 1.) < 1.e-12);
            else
                CHECK(!row.pc);
        }
    };
    check_rows(ledger, {});
    check_rows(tracks(30., {.invalid = true}), pair_screen::Reason::invalid_covariance);
    check_rows(tracks(30., {.speed = 0.}), pair_screen::Reason::unresolved_tca);
    // The primary's null direction disappears on projection. A CARA method may use
    // the resulting plane, but its presence cannot relax disk or external sampling.
    const auto singular = tracks(30., {.deterministic_z = true});
    auto mixed = request;
    mixed.prepare_plane = true;
    const auto visit = ps::evaluate(singular, mixed).value().visits.at(0);
    CHECK(!visit.plane && visit.plane_reason == ps::Reason::invalid_covariance);
    CHECK(visit.estimates.size() == 4);
    for (const auto& row : visit.estimates) {
        if (row.method == disk)
            CHECK(!row.pc && row.reason == ps::Reason::invalid_covariance);
        else
            CHECK(row.pc && std::abs(row.pc->value / displaced_pc - 1.) < 1.e-12);
    }
    mixed.covariance_policy = pc::CovariancePolicy::strict;
    const auto strict = ps::evaluate(singular, mixed).value().visits.at(0);
    for (const auto& row : strict.estimates)
        CHECK(!row.pc && row.reason == ps::Reason::invalid_covariance);
    request.secondary.reset();
    check_rows(ledger, pair_screen::Reason::missing_radius);
    request.methods = {disk, elrod, disk};
    invalid();
    request.methods = {static_cast<ps::Method>(-1)};
    invalid();

    // At 100 standard deviations, Foster rejects saturation. The centered disk has
    // analytic mass 1 - exp(-5000), which rounds to 1 in binary64.
    request.methods = {foster, disk};
    request.sphere.radius_m = 800.;
    request.secondary = HardBodyRadius{498.};
    const auto fast = tracks(0., {.speed = 1000.});
    const auto result = ps::evaluate(fast, request).value();
    const auto& rows = result.visits.at(0).estimates;
    CHECK(rows.size() == 2 && !rows[0].pc &&
          rows[0].reason == pair_screen::Reason::numerical_range);
    CHECK(rows.size() == 2 && rows[1].pc && rows[1].pc->value == 1. &&
          rows[1].reason == pair_screen::Reason::none);
}
} // namespace

/// @brief Check screening and physical contact independently, including clipped and missing spans.
/// @return Nonzero if any analytic or availability check fails.
int main() {
    // A proposed path changes the any-time decision only between two complete screens.
    {
        using enum ps::Decision;
        using C = ps::Change;
        const auto decided = [](ps::Decision decision, bool complete = true) {
            ps::Result result;
            result.decision = decision;
            result.complete = complete;
            return result;
        };
        static_assert(ps::change_name(C::introduced) == "introduced" &&
                      ps::change_name(C::removed) == "removed" &&
                      ps::change_name(C::inside_both) == "inside_both" &&
                      ps::change_name(C::outside_both) == "outside_both" &&
                      ps::change_name(C::indeterminate) == "indeterminate");
        CHECK(ps::change(decided(outside), decided(inside)) == C::introduced);
        CHECK(ps::change(decided(inside), decided(outside)) == C::removed);
        CHECK(ps::change(decided(inside), decided(inside)) == C::inside_both);
        CHECK(ps::change(decided(outside), decided(outside)) == C::outside_both);
        CHECK(ps::change(decided(outside, false), decided(inside)) == C::indeterminate);
        CHECK(ps::change(decided(inside), decided(indeterminate)) == C::indeterminate);
    }
    // The four pair-screen estimators take their identity from the method registry.
    {
        using M = ps::Method;
        static_assert(ps::method_name(M::disk) == "disk" &&
                      ps::method_name(M::foster) == "foster" &&
                      ps::method_name(M::principal_circle) == "principal_circle");
        CHECK(ps::registered(M::foster) == methods::Method::foster_circle &&
              ps::registered(M::elrod) == methods::Method::elrod);
        CHECK(ps::method_id(M::disk) == "conjkit.pc.disk" &&
              ps::method_id(M::elrod) == "conjkit.pc.elrod" &&
              ps::method_id(M::foster) == "conjkit.pc.foster.circle" &&
              ps::method_id(M::principal_circle) == "conjkit.pc.principal_circle");
        CHECK(ps::find_method("elrod") == M::elrod &&
              ps::find_method("conjkit.pc.principal_circle") == M::principal_circle &&
              ps::find_method("conjkit.pc.foster.circle") == M::foster);
        CHECK(!ps::find_method("pc") && !ps::find_method("") &&
              !ps::find_method("conjkit.pc.principal_square"));
    }
    namespace mc = trajectory_mc;
    const mc::Plan plan{.trials = 3, .seed = 13, .modes = 3, .combined = {5.}, .iid = true};
    const auto draws = [](const mc::Draw& draw) {
        CHECK(draw.normal.size() == 3 && std::isfinite(draw.normal.back()));
        return tracks(draw.index == 0 ? 1. : 7.);
    };
    const auto sampled = mc::run(plan, draws).value();
    CHECK(sampled.hits == 1 && sampled.fraction == 1. / 3. && sampled.statistics);
    // Equal hit counts can mask offsetting decisions on different draws.
    const auto flipped = mc::refine(plan, draws, [](const mc::Draw& draw) {
                             return tracks(draw.index == 1 ? 1. : 7.);
                         }).value();
    CHECK(flipped.delta == 0. && flipped.changed == 2 && flipped.disagreement &&
          flipped.disagreement->fraction == 2. / 3.);
    const auto grazing = mc::refine(plan, draws, [](const mc::Draw&) { return tracks(5.); });
    CHECK(grazing && !grazing->changed && !grazing->delta && !grazing->disagreement);
    const auto failed =
        mc::run(plan, [](const mc::Draw& draw) -> std::expected<tr::Ledger, mc::Error> {
            if (draw.index == 1) return std::unexpected(mc::Error::source_failure);
            return tracks(draw.index == 0 ? 0. : 7.);
        }).value();
    CHECK(failed.hits == 1 && failed.reason == mc::Error::source_failure && !failed.fraction &&
          !failed.statistics && failed.outcomes.size() == 3 && !failed.outcomes[1].has_value());
    CHECK(!mc::run({}, draws));
    CHECK(!mc::run(plan, {}));
    CHECK(!mc::run(plan, [](const mc::Draw&) { return tracks(5.); })->fraction);
    ps::Request request{{80.}, HardBodyRadius{2.}, HardBodyRadius{3.}, ps::Method::disk, true};
    const auto run = [&](const tr::Ledger& ledger) {
        return ps::evaluate(ledger, request).value();
    };
    const auto displaced = tracks(30.);
    checked_analysis(displaced);
    compare(displaced, request);
    const auto hit = run(displaced);
    CHECK(hit.complete && hit.decision == ps::Decision::inside &&
          hit.contact == ps::Decision::outside);
    CHECK(hit.visits.size() == 1 && hit.visits[0].confirmed && hit.gaps.empty());
    const auto& visit = hit.visits.at(0);
    const double half = std::sqrt(80. * 80. - 30. * 30.) / 100.;
    bracket(visit.entry, 5. - half);
    bracket(visit.tca, 5.);
    bracket(visit.exit, 5. + half);
    CHECK(std::abs(visit.miss_m.value() - 30.) < 1.e-10);
    CHECK(std::abs(visit.clearance_m.value() - 25.) < 1.e-10);
    CHECK(visit.estimates.empty() && visit.pc);
    CHECK(visit.speed_mps == 100. && visit.velocity_mps == Vec3{0., 0., 100.});
    const auto norm = std::hypot(7.e6, 37500.);
    CHECK(visit.rtn_m && std::abs((*visit.rtn_m)[0] - 30. * 7.e6 / norm) < 1.e-9 &&
          std::abs((*visit.rtn_m)[1] + 30. * 37500. / norm) < 1.e-8 &&
          std::abs((*visit.rtn_m)[2]) < 1.e-4);

    // At 5 s each marginal is 12.5 I m². Relative variance is 25 m² and HBR is 5 m.
    const auto central = tracks(0.);
    for (auto m :
         {ps::Method::disk, ps::Method::elrod, ps::Method::foster, ps::Method::principal_circle}) {
        request.method = m;
        const auto result = run(central);
        CHECK(result.complete && result.contact == ps::Decision::inside);
        const auto& v = result.visits.at(0);
        CHECK(v.clearance_m.value() < 0. && v.pc && v.pc_reason == pair_screen::Reason::none);
        CHECK(v.pc && std::abs(v.pc->value / -std::expm1(-.5) - 1.) < 1.e-12);
        const auto pc = run(displaced).visits.at(0).pc;
        CHECK(pc && std::abs(pc->value / displaced_pc - 1.) < 1.e-12);
    }
    // Each marginal may cover a different side of the same physical TCA.
    for (const auto setup : {Setup{.first = {0, 5}}, Setup{.first = {5, 10}},
                             Setup{.first = {0, 5}, .second = {5, 10}}}) {
        const auto knot = run(tracks(30., setup)).visits.at(0);
        CHECK(knot.pc && std::abs(knot.pc->value / displaced_pc - 1.) < 1.e-12);
    }
    const auto late = run(tracks(30., {.center = 5.000000001, .first = {0, 5}})).visits.at(0);
    CHECK(!late.pc && late.pc_reason == pair_screen::Reason::missing_covariance);
    // Geometry must resolve a high-speed minimum even with Pc disabled. The
    // unrefined midpoint would overstate the central miss by 1.785 mm.
    const auto selected = request.method;
    request.method.reset();
    for (const auto center : {5., 5.00000000025}) {
        const auto fast = run(tracks(0., {.center = center, .speed = 15000.})).visits.at(0);
        CHECK(fast.miss_m && *fast.miss_m < 1.e-10);
        CHECK(fast.rtn_m && std::abs((*fast.rtn_m)[2]) < 1.e-10 && !fast.pc);
        CHECK(fast.tca && fast.tca_offset_ns);
        if (fast.tca && fast.tca_offset_ns) {
            const auto mid = std::midpoint(fast.tca->earliest().tai_ns, fast.tca->latest().tai_ns);
            const double offset = double(mid - at(5).tai_ns) + *fast.tca_offset_ns;
            CHECK(std::abs(offset - (center - 5.) * 1.e9) < 1.e-6);
        }
    }
    request.method = selected;
    const auto chord = run(tracks(30., {.profile = tr::Profile::linear})).visits.at(0);
    CHECK(chord.speed_mps == 100. && !chord.pc &&
          chord.pc_reason == pair_screen::Reason::linear_interpolation);
    const auto bad = run(tracks(30., {.invalid = true})).visits.at(0);
    CHECK(bad.confirmed && !bad.pc && bad.pc_reason == pair_screen::Reason::invalid_covariance);
    const auto clipped = run(tracks(30., {.center = -0.1})).visits.at(0);
    CHECK(!clipped.entry && clipped.exit && !clipped.pc &&
          clipped.pc_reason == pair_screen::Reason::window_boundary);
    const auto gap = run(tracks(30., {.spacing = 5s}));
    CHECK(!gap.complete && gap.decision == ps::Decision::indeterminate &&
          gap.coverage.missing == 2);
    CHECK(gap.gaps.size() == 2 && gap.gaps[0].reason == pair_screen::Reason::spacing_limit);
    const auto early =
        run(tracks(30., {.center = 2., .spacing = 5s, .first = {0, 4}, .second = {0, 4}}));
    CHECK(!early.complete && early.coverage.missing == 2 && early.decision == ps::Decision::inside);
    const auto& first = early.visits.at(0);
    bracket(first.tca, 2.);
    CHECK(first.pc && first.entry && first.exit && first.miss_m == 30.);
    CHECK(run(tracks(90.)).decision == ps::Decision::outside);
    CHECK(run(tracks(80.)).decision == ps::Decision::indeterminate);
    CHECK(run(tracks(5.)).contact == ps::Decision::indeterminate);
    request.independent = false;
    CHECK(run(central).visits.at(0).pc_reason == pair_screen::Reason::missing_dependence);
    request.secondary.reset();
    const auto unknown = run(central);
    CHECK(!unknown.combined && !unknown.contact && !unknown.visits.at(0).clearance_m);
    request.secondary = HardBodyRadius{79.};
    const auto rejection = ps::evaluate(central, request);
    CHECK(!rejection && rejection.error() == ps::Failure{ps::Error::invalid_radius});
    // A screen that cannot run says why. Directed rounding is a fault of the environment,
    // which the failure of the scheduler names, and not of the pair or its radii.
    request.secondary = HardBodyRadius{3.};
    const auto rounding = std::fegetround();
    if (std::fesetround(FE_DOWNWARD) == 0) {
        const auto unsupported = ps::evaluate(central, request);
        CHECK(std::fesetround(rounding) == 0);
        CHECK(!unsupported &&
              unsupported.error() == ps::Failure{schedule::Error::unsupported_environment});
    }
    CHECK(ps::evaluate(central, request).has_value());
    return finish();
}
