/**
 * @file test_reporting.cpp
 * @brief Test public reporting criteria with exact and uncertain inputs.
 * @author Watson
 */
#include "check.hpp"
#include <conjkit/reporting/near_earth.hpp>

#include <array>
#include <cmath>
#include <limits>

using namespace conjkit;
using reporting::replay;
using enum Match;
using enum Service;
using Source::hac, Source::owner_ephemeris;

namespace {
/// Reporting day in integer nanoseconds.
constexpr std::int64_t day = 86'400'000'000'000LL;
/// Common screening epoch in TAI for the synthetic cases.
constexpr Instant epoch{1'800'000'000'000'000'000LL};
/// Version 1.7 factory used to select reporting rows.
constexpr auto profile = ReportingProfile::near_earth_v17;

/**
 * @brief Construct an eligible event with a point time of closest approach.
 * @param p Profile associated with the supplied upstream eligibility.
 * @param lead_ns Nanoseconds from the fixture screening epoch to closest approach.
 * @param miss Overall miss distance in meters.
 * @param pc Optional dimensionless probability evidence.
 * @return Synthetic observation for the requested combination of inputs.
 */
ProviderEvent event(ReportingProfile p, std::int64_t lead_ns, double miss,
                    std::optional<Probability> pc) {
    ProviderEvent e{};
    e.observation = {.primary = 10, .secondary = 20, .message_id = 45, .revision = 1};
    e.screen = ScreenEvidence{p, yes};
    e.screened_at = epoch;
    e.tca = TcaWindow::point(Instant{epoch.tai_ns + lead_ns});
    e.miss = *MissMeters::binary64(miss);
    e.pc = pc;
    return e;
}

/**
 * @brief Check both reporting products and the nonthrowing replay contract.
 * @param e Provider observation under test.
 * @param p Reporting criteria to apply.
 * @param routine Expected routine outcome.
 * @param emergency Expected emergency outcome.
 */
void expect(const ProviderEvent& e, ReportingProfile p, Match routine, Match emergency) {
    static_assert(noexcept(replay(e, p)));
    auto result = replay(e, p);
    CHECK(result && result->routine.match == routine && result->emergency.match == emergency);
}

/// Exercise Basic and Advanced rows with available, uncertain and missing inputs.
void handbook_rows() {
    const auto bh = profile(basic, hac);
    const auto bo = profile(basic, owner_ephemeris);
    const auto ah = profile(advanced, hac);
    const auto ao = profile(advanced, owner_ephemeris);
    const auto routine = *Probability::decimal(1, -7);
    const auto emergency = *Probability::decimal(1, -4);
    const auto unavailable = std::nullopt;
    expect(event(bh, 3 * day, 1000, routine), bh, yes, no);
    expect(event(bo, 3 * day, 1000, emergency), bo, yes, yes);
    expect(event(bh, day, 137, *Probability::decimal(1, -8)), bh, no, no);
    expect(event(bh, day, 137, *Probability::enclosure(9.99e-8, 1.01e-7)), bh, unknown, no);
    expect(event(bh, day, 137, unavailable), bh, unknown, unknown);
    expect(event(ah, 5 * day, 2000, routine), ah, yes, no);
    expect(event(ah, 2 * day, 1001, emergency), ah, yes, no);
    expect(event(ao, 7 * day, 2000, unavailable), ao, yes, no);
    expect(event(ao, 2 * day, 137, unavailable), ao, yes, unknown);
    expect(event(ao, 2 * day, 137, *Probability::decimal(1, -9)), ao, yes, no);
}

/**
 * @brief Sample the adjacent binary values on both sides of a reporting threshold.
 * @param x Positive threshold below one million.
 * @return Predecessor, threshold and successor in binary64 order.
 */
auto neighbors(double x) {
    return std::array{std::nextafter(x, 0.), x, std::nextafter(x, 1.e6)};
}

/**
 * @brief Compare the replay with direct predicates for a known binary input.
 * @param p Criteria selected by service and source.
 * @param t Nanoseconds from screening to closest approach.
 * @param d Overall miss distance in meters.
 * @param pc Dimensionless collision probability.
 */
void check_point(ReportingProfile p, std::int64_t t, double d, double pc) {
    const bool close = t <= 3 * day && d <= 1000;
    const bool routine = p.service == basic ? close && pc >= 1e-7
                         : p.source == hac  ? t <= 5 * day && pc >= 1e-7
                                            : t <= 7 * day;
    expect(event(p, t, d, *Probability::binary64(pc)), p, routine ? yes : no,
           close && pc >= 1e-4 ? yes : no);
}

/// Cross service, source, duration, distance and probability boundaries.
void boundary_grid() {
    // Exercise the original binary comparator grid with one-nanosecond time steps.
    for (const auto p : {profile(basic, hac), profile(basic, owner_ephemeris),
                         profile(advanced, hac), profile(advanced, owner_ephemeris)}) {
        for (auto limit : {3 * day, 5 * day, 7 * day})
            for (auto t : {limit - 1, limit, limit + 1})
                for (double d : neighbors(1000.))
                    for (double cut : {1e-7, 1e-4})
                        for (double pc : neighbors(cut))
                            check_point(p, t, d, pc);

        for (auto prob : neighbors(1e-8))
            check_point(p, day, 150, prob);
    }
}

/// @brief Compare the same input against each service and source with verified eligibility.
/// @param pc Probability at a comparison point or an enclosure around it.
/// @param routine Basic or Advanced HAC expectation.
/// @param emergency Emergency expectation for every service.
void probability_case(Probability pc, Match routine, Match emergency) {
    for (const auto p :
         {profile(basic, hac), profile(basic, owner_ephemeris), profile(advanced, hac)})
        expect(event(p, day, 1000., pc), p, routine, emergency);
    const auto owner = profile(advanced, owner_ephemeris);
    expect(event(owner, day, 1000., pc), owner, yes, emergency);
}

/// @brief Check exact tokens and rounded binary points independently of real enclosures.
void probability_boundaries() {
    /// @brief Expectations below a decimal threshold and at or above it.
    struct Outcomes {
        int exponent;                        ///< Decimal power before coefficient scaling.
        double binary;                       ///< Rounded binary64 comparison value.
        Match routine_below, routine_at;     ///< Ordered routine decisions.
        Match emergency_below, emergency_at; ///< Ordered emergency decisions.
    };
    for (const auto& row :
         {Outcomes{-8, 1e-8, no, no, no, no}, Outcomes{-7, 1e-7, no, yes, no, no},
          Outcomes{-6, 1e-6, yes, yes, no, no}, Outcomes{-4, 1e-4, yes, yes, no, yes}}) {
        const auto [lo, center, hi] = neighbors(row.binary);
        constexpr std::int64_t scale = 100'000'000'000'000'000LL;
        probability_case(*Probability::decimal(scale - 1, row.exponent - 17), row.routine_below,
                         row.emergency_below);
        probability_case(*Probability::decimal(1, row.exponent), row.routine_at, row.emergency_at);
        probability_case(*Probability::decimal(scale + 1, row.exponent - 17), row.routine_at,
                         row.emergency_at);
        probability_case(*Probability::binary64(lo), row.routine_below, row.emergency_below);
        probability_case(*Probability::binary64(center), row.routine_at, row.emergency_at);
        probability_case(*Probability::binary64(hi), row.routine_at, row.emergency_at);
        probability_case(*Probability::enclosure(lo, lo), row.routine_below, row.emergency_below);
        probability_case(*Probability::enclosure(hi, hi), row.routine_at, row.emergency_at);
        probability_case(*Probability::enclosure(lo, hi),
                         row.routine_below == row.routine_at ? row.routine_at : unknown,
                         row.emergency_below == row.emergency_at ? row.emergency_at : unknown);
    }
    // The binary literal for the routine cut lies below the decimal threshold.
    const auto [rl, rr, rh] = neighbors(1e-7);
    probability_case(*Probability::enclosure(rl, rr), no, no);
    probability_case(*Probability::enclosure(rr, rr), no, no);
    probability_case(*Probability::enclosure(rr, rh), unknown, no);
    // The binary literal for the emergency cut lies above the decimal threshold.
    const auto [el, er, eh] = neighbors(1e-4);
    probability_case(*Probability::enclosure(el, er), yes, unknown);
    probability_case(*Probability::enclosure(er, er), yes, yes);
    probability_case(*Probability::enclosure(er, eh), yes, yes);
    probability_case(*Probability::decimal(0, 0), no, no);
}

/// @brief Isolate screening, timing and miss evidence while the Pc condition qualifies.
void eligibility_boundaries() {
    constexpr std::array profiles{profile(basic, hac), profile(basic, owner_ephemeris),
                                  profile(advanced, hac), profile(advanced, owner_ephemeris)};
    for (auto p : profiles) {
        auto e = event(p, 0, 1000., *Probability::decimal(1, -4));
        e.screen.reset();
        expect(e, p, unknown, unknown);
        const auto absent = replay(e, p);
        CHECK(absent && absent->routine.unresolved == Reason::eligibility &&
              absent->emergency.unresolved == Reason::eligibility);
        for (auto other : profiles) {
            if (other == p) continue;
            e.screen = ScreenEvidence{other, yes};
            const auto conflict = replay(e, p);
            CHECK(!conflict && conflict.error() == Fault::profile_mismatch);
        }
        for (auto eligible : {no, unknown, yes}) {
            e.screen = ScreenEvidence{p, eligible};
            expect(e, p, eligible, eligible);
        }
        const Instant past{epoch.tai_ns - 1};
        const Instant future{epoch.tai_ns + 1};
        e.tca = TcaWindow::point(past);
        expect(e, p, no, no);
        e.tca = *TcaWindow::between(past, future);
        expect(e, p, unknown, unknown);
        const auto across = replay(e, p);
        CHECK(across && across->time == TimeState::overlaps_epoch &&
              across->routine.unresolved == Reason::time &&
              across->emergency.unresolved == Reason::time);
        e.tca = *TcaWindow::between(epoch, future);
        expect(e, p, yes, yes);
        e.tca = TcaWindow::point(future);
        expect(e, p, yes, yes);

        const auto [lo, center, hi] = neighbors(1000.);
        const bool basic_miss = p.service == basic;
        e.miss = *MissMeters::enclosure(lo, center);
        expect(e, p, yes, yes);
        e.miss = *MissMeters::enclosure(center, hi);
        expect(e, p, basic_miss ? unknown : yes, unknown);
        e.miss = *MissMeters::enclosure(hi, hi);
        expect(e, p, basic_miss ? no : yes, no);
        e.miss = *MissMeters::decimal(1, 3);
        expect(e, p, yes, yes);
        e.miss = *MissMeters::decimal(100'000'000'000'000'001LL, -14);
        expect(e, p, basic_miss ? no : yes, no);
        e.miss.reset();
        expect(e, p, basic_miss ? unknown : yes, unknown);
    }
}

/// Exercise exact decimal cuts, rounded binary values and real-value enclosures.
void precision() {
    const auto p = profile(basic, hac);
    // Both decimals round to the comparator literal in binary64.
    static_assert(9.9999999999999999e-8 == 1e-7);
    auto e = event(p, day, 1000, *Probability::decimal(99999999999999999LL, -24));
    expect(e, p, no, no);
    e.pc = *Probability::decimal(100000000000000001LL, -24);
    expect(e, p, yes, no);
    e.pc = *Probability::decimal(99999999999999999LL, -21);
    expect(e, p, yes, no);
    e.pc = *Probability::decimal(100000000000000001LL, -21);
    expect(e, p, yes, yes);
    e.miss = *MissMeters::decimal(100000000000000001LL, -14);
    expect(e, p, no, no);
    e.miss = *MissMeters::decimal(99999999999999999LL, -14);
    expect(e, p, yes, yes);
    e.pc = *Probability::enclosure(0.99995e-4, 1.00005e-4);
    expect(e, p, yes, unknown);
    e.pc = *Probability::enclosure(1e-7, std::nextafter(1e-7, 1.));
    expect(e, p, unknown, no);
    e.pc = *Probability::enclosure(1e-7, 1e-7); // Both endpoints below the real cut.
    expect(e, p, no, no);
    e.pc = *Probability::binary64(1e-7); // Replay a binary comparator instead.
    expect(e, p, yes, no);
    e.pc = *Probability::enclosure(1e-4, 1e-4);
    expect(e, p, yes, yes);
    e.miss = *MissMeters::enclosure(999.5, 1000.5);
    expect(e, p, unknown, unknown);
    e.miss.reset();
    expect(e, p, unknown, unknown);
}

/// Check when overlapping intervals affect one, both or neither reporting product.
void overlapping_inputs() {
    const auto ao = profile(advanced, owner_ephemeris);
    auto e = event(ao, day, 100, std::nullopt);
    e.tca = *TcaWindow::between(epoch, Instant{epoch.tai_ns + 3 * day});
    e.miss = *MissMeters::enclosure(100, 200);
    expect(e, ao, yes, unknown);
    e.pc = *Probability::enclosure(std::nextafter(1e-4, 0.), std::nextafter(1e-4, 1.));
    expect(e, ao, yes, unknown);
    e.pc = *Probability::binary64(1e-4);
    expect(e, ao, yes, yes);
    e.screen->eligible = unknown;
    expect(e, ao, unknown, unknown);
    e.screen->eligible = no;
    expect(e, ao, no, no);
    e.screen->eligible = yes;
    e.miss = *MissMeters::enclosure(999.5, 1000.5);
    expect(e, ao, yes, unknown);

    const auto ah = profile(advanced, hac);
    e.screen = ScreenEvidence{ah, yes};
    e.tca = *TcaWindow::between(Instant{epoch.tai_ns + 3 * day}, Instant{epoch.tai_ns + 5 * day});
    expect(e, ah, yes, unknown);
    e.tca = *TcaWindow::between(Instant{epoch.tai_ns + 4 * day}, Instant{epoch.tai_ns + 6 * day});
    expect(e, ah, unknown, no);
    e.miss.reset();
    e.tca = TcaWindow::point(epoch);
    e.pc = *Probability::binary64(0.);
    expect(e, ah, no, no);

    const auto bh = profile(basic, hac);
    e.screen = ScreenEvidence{bh, yes};
    e.pc = *Probability::binary64(1e-7);
    expect(e, bh, unknown, no);
    e.pc = *Probability::binary64(1e-4);
    e.tca.reset();
    expect(e, bh, unknown, unknown);
}

/// Verify time availability, retained notifications and per-condition reason masks.
void time_and_evidence() {
    const auto p = profile(basic, hac);
    auto e = event(p, 0, 1., *Probability::binary64(1.));
    expect(e, p, yes, yes);
    e.observation.received_at = epoch;
    e.observation.cdm_received = true;
    e.observation.can_received = true;
    e.screened_at.reset();
    expect(e, p, unknown, unknown);
    auto r = replay(e, p);
    CHECK(r && r->time == TimeState::unavailable && r->routine.unresolved == Reason::time);
    e.screened_at = epoch;
    e.tca = TcaWindow::point(Instant{epoch.tai_ns - 1});
    expect(e, p, no, no);
    r = replay(e, p);
    CHECK(r && r->time == TimeState::past && r->routine.failed == Reason::time);
    CHECK(e.observation.cdm_received && e.observation.can_received);
    e.tca = *TcaWindow::between(Instant{epoch.tai_ns - 1}, epoch);
    expect(e, p, unknown, unknown);
    r = replay(e, p);
    CHECK(r && r->time == TimeState::overlaps_epoch);
    e.tca.reset();
    e.screen.reset();
    e.miss.reset();
    e.pc.reset();
    expect(e, p, unknown, unknown);
    r = replay(e, p);
    CHECK(r && r->emergency.unresolved ==
                   (Reason::eligibility | Reason::time | Reason::distance | Reason::pc));
    CHECK(r && has_reason(r->routine.unresolved, Reason::distance));
    CHECK(r && !has_reason(r->routine.failed, Reason::time));
    e.screen = ScreenEvidence{p, no};
    expect(e, p, no, no);
    r = replay(e, p);
    CHECK(r && r->routine.failed == Reason::eligibility &&
          r->routine.unresolved == (Reason::time | Reason::distance | Reason::pc));

    for (auto limit : {3 * day, 5 * day, 7 * day}) {
        const auto q =
            limit == 3 * day ? p : profile(advanced, limit == 5 * day ? hac : owner_ephemeris);
        auto f = event(q, day, 100, *Probability::binary64(1.));
        f.tca = *TcaWindow::between(Instant{epoch.tai_ns + limit - 1},
                                    Instant{epoch.tai_ns + limit + 1});
        expect(f, q, unknown, limit == 3 * day ? unknown : no);
    }
    const auto q = profile(advanced, owner_ephemeris);
    e = event(q, day, 2000, std::nullopt);
    e.screen->eligible = unknown;
    expect(e, q, unknown, no);
    e.screen->eligible = yes;
    e.miss.reset();
    expect(e, q, yes, unknown);
    r = replay(e, q);
    CHECK(r && r->routine.unresolved == Reason::none);
}
} // namespace

/**
 * @brief Run the complete set of near-Earth reporting comparisons.
 * @return Zero if the replay matched every expectation and one otherwise.
 */
int main() {
    handbook_rows();
    boundary_grid();
    probability_boundaries();
    eligibility_boundaries();
    precision();
    overlapping_inputs();
    time_and_evidence();
    return finish();
}
