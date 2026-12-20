/**
 * @file evidence.cpp
 * @brief Exercise every evidence class at both assessment boundaries.
 * @author Watson
 */
#include "reporting/subcase.hpp"
#include <conjkit/audit.hpp>
#include <array>
#include <cmath>

using namespace conjkit;
namespace e = conjkit::evidence;

/// @brief Cross numerical representations, independent expectations and stale records.
/// @return One on any unjustified low-risk disposition or failed positive control.
int main() {
    const auto hash = digest::sha256("study");
    e::Scope scope{hash,
                   42,
                   1,
                   {50},
                   {80},
                   sequence::Code::independent_enclosure,
                   digest::sha256("Gaussian trajectory overlap, SI"),
                   e::Predicate::overlap};
    scope.support = sequence::Support::interval;
    scope.origin = Instant{50};
    scope.identity = {1,    2,    11,   12,   1.,   sequence::Provider::ephemeris,
                      hash, hash, hash, hash, hash, hash};
    const std::array required{scope};
    const std::array<std::uint64_t, 1> ids{1};
    constexpr Instant now{10};
    const assessment::Evidence geometry{.miss = *MissMeters::enclosure(5, 6),
                                        .radius = *MissMeters::enclosure(1, 2),
                                        .coverage_complete = true,
                                        .valid_until = Instant{20},
                                        .review_by = Instant{30}};
    // A matching key alone must never turn a local estimator into a full-window proof.
    const auto reject = [&](const e::Record& record) {
        constexpr double cut = 1.e-6;
        const auto& claim = record.scope;
        CHECK(!e::matches({claim}, record, now));
        CHECK(!e::bound(claim, record, now));
        CHECK(e::post(claim, record, cut, now) == Match::unknown);
        const auto assessed = e::assess(geometry, claim, record, {cut}, now);
        CHECK(assessed && assessed->probability == Match::unknown);
        const std::array roster{claim};
        const audit::Review policy{hash, now, cut, true, true, true, true, roster};
        audit::Variant variant{1, hash, {20}, true, true, true, true, 0.};
        variant.support = record;
        const auto result = audit::review(policy, ids, std::array{variant});
        if (claim.predicate == e::Predicate::overlap)
            CHECK(result && result->unresolved == 1 && !result->ready_for_review());
        else
            CHECK(result == std::unexpected(audit::Error::identity));
    };
    const e::Record proof{scope,
                          {1},
                          {20},
                          hash,
                          e::Source::independent,
                          e::Status::applicable,
                          Enclosure{0., 1.e-10}};
    using Code = sequence::Code;
    CHECK(e::matches({scope}, proof, now) && e::bound(scope, proof, now));
    CHECK(e::encode(proof).find("\"method\":60,") != std::string::npos);
    for (const auto method :
         {Code::none, Code::plane, Code::scaled, Code::upper, Code::reduced, Code::reduced_full,
          Code::reduced_plane, Code::integrated, Code::extended, Code::plane_substitution,
          Code::sample, Code::external}) {
        auto record = proof;
        record.scope.method = method;
        reject(record);
    }
    // Alter both sides of each comparison to isolate method and value semantics from equality.
    const auto invalid = [&](auto change) {
        auto modified = proof;
        change(modified);
        reject(modified);
    };
    invalid([](auto& r) { r.scope.predicate = e::Predicate::entry; });
    invalid([](auto& r) { r.scope.quantity = e::Quantity::entries; });
    invalid([](auto& r) { r.scope.identity.provider = sequence::Provider::encounter; });
    invalid([](auto& r) { r.scope.design = sequence::Design{100, .95}; });
    invalid([](auto& r) { r.scope.offset_s = 2.e-3; });
    invalid([](auto& r) { r.scope.pieces.push_back({{50}, 0., 29.5e-9, false, true}); });
    invalid([](auto& r) { r.scope.pieces.push_back({{50}, 0., 29.5e-9, true, false}); });
    invalid([](auto& r) {
        r.scope.support = sequence::Support::intervals;
        r.scope.pieces.push_back({{50}, 0., 10.e-9});
    });
    invalid([](auto& r) { r.value = e::Point{1.e-10}; });
    invalid([](auto& r) { r.source = e::Source::local; });
    invalid([](auto& r) { r.source = e::Source::provider; });
    invalid([](auto& r) { r.adopted = Code::integrated; });
    invalid([](auto& r) { r.nc = 0.; });
    invalid([](auto& r) { r.entry_upper = e::ModelUpper{0.}; });
    invalid([](auto& r) { r.interpretation = rates::Probability::single_entry; });
    invalid([](auto& r) { r.attempts.emplace_back(); });
    invalid([](auto& r) {
        r.requested = e::RequestedDomain{r.scope};
        r.requested->scope.method = Code::plane;
    });
    invalid([](auto& r) {
        r.reasons.push_back({sequence::Stage::plane, sequence::Impact::inputs,
                             sequence::Issue::covariance, sequence::State::success,
                             sequence::Stage::sample});
    });
    // Even when both sides agree, the measurements must match the producing method.
    auto measured = scope;
    measured.quantity = e::Quantity::entries;
    measured.predicate = e::Predicate::entry;
    measured.method = Code::integrated;
    measured.identity.provider = sequence::Provider::kepler;
    measured.pieces = {{{50}, 0., 29.5e-9}};
    const auto joins = [&](const e::Scope& actual) {
        sequence::Trace trace{};
        trace.adopted = Code::integrated;
        trace.integral_state = sequence::State::success;
        trace.integral_attempted = true;
        trace.integral = sequence::Integral{*rates::interpret(.1, rates::Probability::single_entry),
                                            {},
                                            sequence::EvaluatedDomain{actual}};
        trace.pc = .1;
        trace.review = false;
        const auto record = e::from_trace(actual, trace, now, {20}, hash);
        return e::matches({actual}, record, now);
    };
    CHECK(joins(measured));
    const auto reject_join = [&](auto mutate) {
        auto inconsistent = measured;
        mutate(inconsistent);
        CHECK(!joins(inconsistent));
    };
    reject_join([](auto& s) { s.method = Code::extended; });
    reject_join([](auto& s) { s.identity.provider = sequence::Provider::simulation; });
    reject_join([](auto& s) { s.pieces.clear(); });
    reject_join([](auto& s) { s.origin = Instant{49}; });
    reject_join([](auto& s) {
        s.support = sequence::Support::intervals;
        s.pieces.push_back({{50}, 24.e-9, 29.5e-9});
    });
    auto split = measured;
    split.support = sequence::Support::intervals;
    split.pieces = {{{50}, 0., 10.e-9}, {{50}, 20.e-9, 29.5e-9}};
    CHECK(joins(split));
    split.end = {81};
    CHECK(!joins(split));
    sequence::Trace purported{};
    purported.adopted = Code::independent_enclosure;
    purported.plane_domain = e::EvaluatedDomain{scope};
    purported.pc = 0.;
    CHECK(!purported.domain());
    const auto local = e::from_trace(scope, purported, now, {20}, hash);
    CHECK(local.status == e::Status::unavailable &&
          std::holds_alternative<e::Unavailable>(local.value));
    CHECK(!e::bound(scope, local, now));
    auto encounter = proof;
    encounter.scope.method = Code::plane;
    encounter.scope.predicate = e::Predicate::plane;
    encounter.scope.support = sequence::Support::plane;
    encounter.scope.identity.provider = sequence::Provider::encounter;
    encounter.scope.begin = encounter.scope.end = {};
    reject(encounter);
    encounter.source = e::Source::local;
    encounter.value = e::Point{1.e-10};
    CHECK(e::matches({encounter.scope}, encounter, now));
    CHECK(!e::bound(encounter.scope, encounter, now));
    CHECK(e::post(encounter.scope, encounter, 1.e-6, now) == Match::unknown);
    for (double cut : {1e-8, 1e-7, 1e-6, 1e-4, .02731}) {
        auto lo = std::nextafter(cut, 0.), hi = std::nextafter(cut, 1.);
        const audit::Review policy{hash, now, cut, true, true, true, true, required};
        audit::Variant v{1, hash, {20}, true, true, true, true, 0.};
        auto ready = [&]() {
            auto f = audit::review(policy, ids, std::array{v});
            CHECK(f);
            return f && f->ready_for_review();
        };
        CHECK(!ready());
        v.post_pc_upper.reset();
        const std::array<e::Value, 6> values{
            e::Unavailable{},  e::Point{lo},
            Enclosure{0, lo},  e::Statistical{{100, 0}, {0, .1, .95}},
            e::ModelUpper{lo}, e::Proxy{lo}};
        for (const auto& value : values) {
            const e::Record original{
                scope, {1}, {20}, hash, e::Source::independent, e::Status::applicable, value};
            const auto verify = [&](const e::Record& r, bool qualified) {
                v.support = r;
                CHECK(ready() == qualified);
                CHECK(e::post(scope, r, cut, now) == (qualified ? Match::yes : Match::unknown));
                auto a = e::assess(geometry, scope, r, {cut}, now);
                CHECK(a && a->priority == (qualified ? assessment::Priority::monitor
                                                     : assessment::Priority::review));
                auto emergency = geometry;
                emergency.observed_emergency = true;
                CHECK(e::assess(emergency, scope, r, {cut}, now)->priority ==
                      assessment::Priority::plan);
            };
            verify(original, std::holds_alternative<Enclosure>(value));
            const auto disqualify = [&](auto mutate) {
                auto changed = original;
                mutate(changed);
                verify(changed, false);
            };
            disqualify([&](auto& r) { r.expires = now; });
            disqualify([](auto& r) { r.provenance = {}; });
            disqualify([](auto& r) { ++r.scope.event; });
            disqualify([](auto& r) { r.scope.run = {}; });
            disqualify([](auto& r) { r.scope.end = {81}; });
            disqualify([](auto& r) { r.scope.method = sequence::Code::extended; });
            disqualify([](auto& r) { r.scope.scenario = 7; });
            disqualify([](auto& r) { r.scope.model = {}; });
            disqualify([](auto& r) { r.source = e::Source::reference; });
            disqualify([](auto& r) { r.status = e::Status::review; });
            disqualify([](auto& r) { r.provenance = digest::sha256("other producer"); });
            disqualify([](auto& r) { r.version = 2; });
            disqualify([](auto& r) { r.scope.support = sequence::Support::unknown; });
            disqualify([](auto& r) { ++r.scope.identity.primary_revision; });
            disqualify([](auto& r) { r.scope.predicate = e::Predicate::entry; });
        }
        for (auto lower : {lo, cut, hi})
            for (auto upper : {lo, cut, hi}) {
                if (lower > upper) continue;
                e::Record r{scope,
                            {1},
                            {20},
                            hash,
                            e::Source::independent,
                            e::Status::applicable,
                            Enclosure{lower, upper}};
                v.support = r;
                CHECK(ready() == (upper <= cut));
                CHECK(e::post(scope, r, cut, now) == (upper <= cut  ? Match::yes
                                                      : lower > cut ? Match::no
                                                                    : Match::unknown));
                auto result = e::assess(geometry, scope, r, {cut}, now);
                CHECK(result && result->probability == (lower >= cut  ? Match::yes
                                                        : upper < cut ? Match::no
                                                                      : Match::unknown));
            }
        auto r = *v.support;
        for (double point : {0., std::numeric_limits<double>::denorm_min(), lo, cut, hi, 1.}) {
            r.value = e::Point{point};
            const auto result = e::assess(geometry, scope, r, {cut}, now);
            CHECK(result && result->probability == Match::unknown &&
                  result->high_estimate == (point >= cut));
            CHECK(e::post(scope, r, cut, now) == Match::unknown);
        }
        r.value = Enclosure{0., 0.};
        CHECK(e::assess(geometry, scope, r, {cut}, now)->probability == Match::no);
        CHECK(e::post(scope, r, cut, now) == Match::yes);
        auto legacy = r;
        legacy.scope.support = sequence::Support::unknown;
        CHECK(!e::bound(legacy.scope, legacy, now));
        r.value = e::Point{cut};
        CHECK(e::assess(geometry, scope, r, {cut}, now)->priority == assessment::Priority::plan);
        r.value = Enclosure{0., lo};
        r.received = {11};
        CHECK(!e::bound(scope, r, now));
        r.received = now;
        r.value = Enclosure{.2, .1};
        CHECK(!e::bound(scope, r, now));
        sequence::Trace t;
        t.pc = lo;
        t.adopted = sequence::Code::plane;
        t.review = false;
        r = e::from_trace(scope, t, now, {20}, hash);
        CHECK(std::holds_alternative<e::Point>(r.value) && !e::bound(scope, r, now));
        t.adopted = sequence::Code::upper;
        r = e::from_trace(scope, t, now, {20}, hash);
        CHECK(std::holds_alternative<e::Proxy>(r.value) && !e::bound(scope, r, now));
    }
    sequence::Plan p;
    p.first = .1;
    p.usage = sequence::Indicators{.covariance = true};
    p.sample = sequence::Mode::automatic;
    p.sample_at = 1.e-7;
    sequence::Engines engines;
    engines.reduction = [] {
        return sequence::Reduction{*rates::interpret(1.e-9, rates::Probability::single_entry),
                                   {},
                                   sequence::Code::reduced_full};
    };
    auto trace = sequence::run(p, engines);
    CHECK(trace && trace->review && trace->applicability_review);
    const auto retained = e::from_trace(scope, *trace, now, {20}, hash);
    CHECK(retained.status == e::Status::review && !retained.reasons.empty());
    const auto encoded = e::encode(retained);
    CHECK(encoded.find("\"resolved_by\":null") != std::string::npos);
    CHECK(encoded.find("\"predicate\":\"entry\"") != std::string::npos);
    CHECK(encoded.find("\"quantity\":\"expected_inward_entries\"") != std::string::npos);
    report_subcase("f9.policy", 0, 0);
    return finish();
}
