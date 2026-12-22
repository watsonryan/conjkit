/**
 * @file scope_141560e.cpp
 * @brief Check physical domains, typed evidence and independent comparison requests.
 * @author Watson
 */
#include "reporting/subcase.hpp"
#include "examples/ground_cases.hpp"
#include <conjkit/elrod.hpp>
#include <conjkit/ephemeris_pc.hpp>
#include <conjkit/foster.hpp>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numbers>

namespace {
using namespace conjkit;
/// @brief Verify both absolute endpoints against the unmodified native integral.
/// @param bytes Original published CDM fixture.
void hall_scope(const std::string& bytes) {
    for (bool high : {false, true}) {
        const auto replay =
            ground_cases::run(bytes, {.high = high, .integral = sequence::Mode::force});
        CHECK(replay && replay->calculation.integral && *replay->calculation.integral);
        if (!replay || !replay->calculation.integral || !*replay->calculation.integral) continue;
        const auto& native = **replay->calculation.integral;
        const auto& record = replay->local;
        constexpr auto epoch = ground_cases::epoch;
        const auto a = std::int64_t(std::floor(1.e9L * native.window.begin_s));
        const auto b = std::int64_t(std::ceil(1.e9L * native.window.end_s));
        CHECK(record.requested &&
              record.requested->scope.method == sequence::Code::independent_enclosure &&
              record.requested->scope.predicate == evidence::Predicate::overlap &&
              record.requested->scope.begin.tai_ns == epoch - 10000000 &&
              record.requested->scope.end.tai_ns == epoch + 10000000);
        const auto& actual = record.scope;
        CHECK(actual.method == sequence::Code::integrated && actual.origin == Instant{epoch});
        CHECK(actual.predicate == evidence::Predicate::entry &&
              actual.quantity == evidence::Quantity::entries);
        CHECK(actual.begin.tai_ns == epoch + a && actual.end.tai_ns == epoch + b);
        CHECK(actual.pieces.size() == 1 && actual.pieces.front().begin_s == native.window.begin_s &&
              actual.pieces.front().end_s == native.window.end_s);
        CHECK(record.nc == native.evidence.nc &&
              std::holds_alternative<evidence::Entries>(record.value));
        CHECK(!evidence::bound(actual, record, record.received));
        CHECK(record.requested && !evidence::matches(*record.requested, record, record.received));
        if (high) CHECK(record.nc && std::abs(*record.nc - .0516408) < 5.e-8);
        std::cout << evidence::encode(record) << '\n';
    }
}
/// @brief Verify exact offset arithmetic and substitution, including an unrepresentable cover.
void offsets() {
    using namespace sequence;
    auto sub_ns = covering({{37}, -.25e-9, .25e-9});
    CHECK(sub_ns && sub_ns->earliest() == Instant{36} && sub_ns->latest() == Instant{38});
    // The binary64 representation of 1 ns exceeds its nominal decimal value.
    auto rounded = covering({{0}, -1.e-9, 1.e-9});
    CHECK(rounded && rounded->earliest().tai_ns == -2 && rounded->latest().tai_ns == 2);
    CHECK(!covering({{INT64_MAX}, -.1, .1}));
    CHECK(!covering({{INT64_MIN}, -.1, .1}));
    CHECK(!covering({{0}, -1.e100, 1.}));
    CHECK(!covering({{0}, 1., 1.}));
    auto exact = covering({{INT64_MIN}, 0., 1.});
    CHECK(exact && exact->earliest() == Instant{INT64_MIN} &&
          exact->latest() == Instant{INT64_MIN + 1000000000});
    Plan plan;
    plan.usage = Indicators{};
    plan.first = .1;
    plan.integral = Mode::force;
    Engines e;
    const auto count = rates::interpret(.1, rates::Probability::single_entry).value();
    Domain reduction{};
    reduction.method = Code::reduced_plane;
    reduction.predicate = Predicate::entry;
    reduction.quantity = Quantity::entries;
    reduction.support = Support::plane;
    reduction.origin = Instant{123};
    Domain integral = reduction;
    integral.method = Code::integrated;
    integral.support = Support::interval;
    integral.begin = {120};
    integral.end = {126};
    e.reduction = [&] {
        return Reduction{count, {}, Code::reduced_plane, {}, EvaluatedDomain{reduction}};
    };
    e.integral = [&](bool) { return Integral{count, {}, EvaluatedDomain{integral}}; };
    auto t = run(plan, e);
    CHECK(t && t->adopted == Code::plane_substitution && t->domain() &&
          t->domain()->scope == reduction);
    if (!t) return;
    auto record = evidence::from_trace(integral, *t, {1}, {20}, digest::sha256("substitution"));
    CHECK(record.requested && record.requested->scope == integral && record.scope == reduction);
}
/// @brief Demonstrate that zero inward crossings do not bound initial occupancy.
void initial() {
    rates::Arc arc{};
    for (unsigned i = 0; i < 3; ++i)
        arc.epoch.position_m2[i][i] = 1.;
    const auto history = rates::integrate(arc, {0., 1.}, {1.}, {.max_step_s = .25});
    const auto occupancy =
        std::erf(1. / std::sqrt(2.)) - std::sqrt(2. / std::numbers::pi) * std::exp(-.5);
    CHECK(history && history->evidence.nc == 0. && !history->evidence.pc);
    CHECK(std::abs(occupancy - .1987480430987992) < 1.e-15);
    if (!history) return;
    sequence::Trace t;
    t.adopted = sequence::Code::integrated;
    t.integral = sequence::Integral{history->evidence, {}};
    const auto hash = digest::sha256("position fixed");
    evidence::Scope s{hash,
                      42,
                      1,
                      {0},
                      {1000000000},
                      sequence::Code::integrated,
                      hash,
                      evidence::Predicate::overlap};
    auto r = evidence::from_trace(s, t, {0}, {10}, hash);
    CHECK(r.scope.predicate == evidence::Predicate::entry && !evidence::bound(s, r, {1}));
    CHECK(evidence::post(s, r, 1.e-4, {1}) == Match::unknown);
}
/// @brief Keep diagnostic comparisons possible while rejecting unauthorized evidence joins.
void external_scope() {
    std::array<ephemeris_pc::Sample, 2> knots{};
    knots[0].epoch = {-10};
    knots[1].epoch = {10};
    for (auto& x : knots) {
        x.position_m2.emplace();
        for (auto i : {0, 1, 2})
            (*x.position_m2)[i][i] = .5;
    }
    constexpr auto frame = encounter::Frame::gcrf;
    auto report =
        ephemeris_pc::evaluate({1, frame, knots}, {2, frame, knots}, {5.}, encounter::Independent{},
                               {.max_spacing = std::chrono::seconds(1),
                                .integration = {.max_step_s = 1.e-8},
                                .transport = ephemeris_pc::Transport::position_only});
    CHECK(report && report->total);
    const auto products = [](std::uint64_t event, digest::Hash manifest) {
        const std::string bytes =
            "CONJKIT-BFMC/1\nprimary=1\nsecondary=2\nevent=" + std::to_string(event) +
            "\nmanifest_sha256=" + digest::hex(manifest) +
            "\ncreated_tai_ns=80\nstart_tai_ns=-10\ntca_tai_ns=0\nstop_tai_ns=10\n"
            "radius_um=5000000\ntrials=1\nmodel=iid-fixed-sphere\nindex,duration_ns,"
            "closest_tai_ns,minimum_um,hit\n0,20,0,1000000,1\n";
        return std::pair{bytes, bfmc::Request{{1, 2, event, manifest, {-10}, {0}, {10}, 5000000, 1},
                                              digest::sha256(bytes),
                                              {90},
                                              {100},
                                              .95,
                                              4096,
                                              1,
                                              1,
                                              23,
                                              24}};
    };
    const auto expected = bfmc::requested(products(42, digest::sha256("manifest42")).second);
    for (auto i : {0, 1, 2}) {
        auto [bytes, request] = products(i == 1 ? 43 : 42, digest::sha256(i == 0   ? "manifest42"
                                                                          : i == 1 ? "manifest43"
                                                                                   : "different"));
        auto product = bfmc::read(bytes, request);
        CHECK(product && report && ephemeris_pc::compare(*report, *product));
        if (!product) continue;
        sequence::Plan plan;
        plan.sample = sequence::Mode::force;
        plan.sample_relative_target = 10.;
        sequence::Engines engines;
        engines.sample = [&] { return product->sample; };
        auto t = sequence::run(plan, engines);
        CHECK(t && t->adopted == sequence::Code::external && !t->review);
        if (!t) continue;
        auto r = evidence::from_trace(expected.scope, *t, {98}, {200}, digest::sha256("untrusted"));
        CHECK(r.scope.event == request.scope.event && r.scope.run == request.scope.manifest);
        CHECK(r.received == Instant{90} && r.provenance == request.product);
        CHECK(evidence::matches(expected, r, {100}) == (i == 0));
        CHECK(!evidence::bound(expected.scope, r, {100}));
        if (i != 0) continue;
        const auto mismatched = [&](auto mutate) {
            auto changed = expected;
            mutate(changed.scope);
            return !evidence::matches(changed, r, {100});
        };
        CHECK(mismatched([](auto& s) {
            s.begin.tai_ns += 2000000;
            s.end.tai_ns += 2000000;
        }));
        CHECK(mismatched([](auto& s) { s.predicate = evidence::Predicate::entry; }));
        CHECK(mismatched([](auto& s) { s.identity.domain[0] ^= 1; }));
        CHECK(mismatched([](auto& s) { s.identity.radius_m += 1; }));
        CHECK(mismatched([](auto& s) { ++s.identity.primary_revision; }));
        CHECK(mismatched([](auto& s) { ++s.identity.secondary_revision; }));
        CHECK(mismatched([](auto& s) { ++s.design->trials; }));
        CHECK(mismatched([](auto& s) { s.design->confidence = .9; }));
        CHECK(mismatched([](auto& s) { s.identity.provenance[0] ^= 1; }));
        CHECK(mismatched([](auto& s) { s.identity.dependence[0] ^= 1; }));
        CHECK(mismatched([](auto& s) { s.model[0] ^= 1; }));
        CHECK(mismatched([](auto& s) { s.origin = Instant{1}; }));
        CHECK(!evidence::matches(expected, r, {89}) && !evidence::matches(expected, r, {200}));
    }
}
/// @brief A geometrical exclusion cannot establish a probability exclusion.
void range_edges() {
    const double variance = 1100. * 1100. / 2.;
    const double minimum_mass = 100. / (2. * variance) * std::exp(-1110. * 1110. / (2. * variance));
    const auto probability = pc::disk({{1100., 0.}, variance, 0., variance}, {10.});
    CHECK(minimum_mass > 2.985e-5 && probability && probability->probability >= minimum_mass);
    const auto singular = pc::disk({{}, 1., 0., 0.}, {1.});
    const auto ill = pc::disk({{}, 1., 0., 1.e-16}, {1.});
    const auto remote = pc::disk({{10000., 0.}, 1., 0., 1.}, {1.});
    CHECK(!remote && remote.error() == pc::Error::numerical_range);
    const auto tiny = pc::disk({{}, 1., 0., 1.}, {1.e-180});
    const auto large = pc::disk({{}, 1., 0., 1.}, {50.});
    CHECK(!singular && singular.error() == pc::Error::not_positive_definite);
    CHECK(!ill && ill.error() == pc::Error::ill_conditioned);
    CHECK(!tiny && tiny.error() == pc::Error::underflow);
    CHECK(large && large->probability == 1. && large->rounded_one);
    encounter::Object a{{{7000000., 0., 0.}, {0., 7500., 0.}},
                        {0},
                        encounter::Frame::gcrf,
                        encounter::Basis::inertial,
                        {}};
    for (int i = 0; i < 3; ++i)
        a.covariance_m2[i][i] = 1.;
    auto b = a;
    b.state.position_m[0] += 1.;
    b.state.velocity_mps[0] += 1.e-12;
    CHECK(!encounter::prepare(a, b, encounter::Independent{}, {1.e-6, 60.}));
}
/// @brief Emit exact input and native points for an independent Decimal comparison.
/// @return Zero after reading every requested radius.
int edges() {
    std::cout << std::setprecision(17);
    for (double x; std::cin >> x;) {
        const pc::Plane p{{}, 100., 0., 100.};
        const auto a = pc::disk(p, {x});
        const auto b = pc::elrod(p, {x});
        const auto c = pc::foster(p, {x});
        if (!a || !b || !c) return 1;
        std::cout << x << ' ' << a->probability << ' ' << b->probability << ' ' << c->probability
                  << '\n';
    }
    return std::cin.eof() ? 0 : 2;
}
} // namespace

/// @brief Exercise the installed numerical and evidence APIs.
/// @param argc One argument in addition to the program name.
/// @param argv Synthetic template file or --edges.
/// @return Nonzero for any failed contract.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    if (std::string_view(argv[1]) == "--edges") return edges();
    std::ifstream file(argv[1]);
    const std::string bytes{std::istreambuf_iterator<char>(file), {}};
    if (bytes.empty()) return 2;
    subcase("f3.hall", [&] { hall_scope(bytes); });
    subcase("f3.offset", offsets);
    subcase("f3.initial", initial);
    subcase("f3.external", external_scope);
    subcase("f7.tails", range_edges);
    return finish();
}
