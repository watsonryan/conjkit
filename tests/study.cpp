/**
 * @file study.cpp
 * @brief Prove pair inventory, transferred risk and lifetimes with analytic Gaussian passages.
 * @author Watson
 */
#include "reporting/subcase.hpp"
#include <conjkit/study.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <future>

namespace {
using namespace conjkit;
using namespace std::chrono;
namespace st = study;

/// @brief Replace a product by one with an edited archive record, through its factory.
/// @tparam Edit Callable taking the record to change.
/// @param p Product replaced in place when the edited record is admissible.
/// @param edit Change applied to a copy of the record.
/// @return Nothing on success, or the factory's rejection with the product unchanged.
template <class Edit> st::Checked<void> amend(st::Product& p, Edit edit) {
    auto record = p.metadata();
    edit(record);
    auto next = p.rebind(std::move(record));
    if (!next) return std::unexpected(next.error());
    p = std::move(*next);
    return {};
}
using M = methods::Method;                   ///< Request identifiers in this suite.
constexpr auto day0 = 2025y / January / 1;   ///< UTC day of the synthetic encounter.
constexpr double center = .3934693402873666; ///< Exact disk mass rounded to binary64.
/// @brief Generate a time from the fixed 37-second offset.
/// @param ms Milliseconds since the first position sample.
/// @return Exact TAI nanoseconds.
Instant at(int ms) {
    return io::Utc{day0, milliseconds(ms)}.to_tai(37s).value();
}
/// @brief Build one supplied product analytically, with constant random position errors.
/// @param id Object letter.
/// @param shifted Additional ten-meter transverse offset.
/// @return Independent owning sample blocks.
st::Product product(char id, bool shifted = false) {
    st::ProductMetadata p;
    io::Oem oem{};
    p.id = id - 'A' + 1;
    p.revision = 1 + shifted;
    oem.object_id = std::string(1, id);
    p.created = at(0);
    p.received = at(0);
    p.expires = at(5);
    p.trusted = true;
    p.conditioning = "synthetic";
    p.error = schedule::ErrorBounds{0., 0.};
    p.source = digest::sha256(oem.object_id + std::to_string(p.revision));
    auto& s = oem.segments.emplace_back();
    s.start = {day0, 0ms};
    s.stop = {day0, 4ms};
    s.frame = io::Frame::gcrf;
    s.interpolation = "HERMITE";
    s.degree = 3;
    for (int u = 0; u <= 4; ++u) {
        const io::Utc epoch{day0, milliseconds(u)};
        const double x = id == 'B' ? 12. * (u - 1) * (u - 3) : id == 'C' ? 6. * (u - 2) : 0.;
        const double vx = id == 'B' ? 24000. * (u - 2) : id == 'C' ? 6000. : 0.;
        const double y = id == 'C' || shifted ? 10. : 0.;
        s.samples.push_back({epoch, {{7000000. + x, 7.5 * u + y, 0.}, {vx, 7500., 0.}}});
        Covariance6 cov{};
        for (unsigned k = 0; k < 3; ++k)
            cov[k][k] = .5;
        s.covariances.push_back({epoch, s.frame, cov});
    }
    return st::Product::from_oem(std::move(p), std::move(oem)).value();
}
/// @brief Return a new temporary to detect any borrowing during preparation.
/// @param step Integration step in seconds.
/// @return Supplied baseline, sparse overlay and two method requests.
st::StudySpec transfer(double step) {
    st::Campaign c;
    c.catalog = {product('A'), product('B'), product('C')};
    c.scenarios = {{"coast"}, {"burn_A", st::Role::candidate, "coast", {product('A', true)}, {1}}};
    c.protected_id = 1;
    c.cutoff = at(0);
    c.window = {at(0), at(4), io::Frame::gcrf, 1ms, 64};
    c.offsets = {{day0, 37s}};
    c.offsets_end = 2025y / January / 2;
    c.radius_m = 1.;
    c.screen_m = 5.;
    c.refinement = {1.e-7, 40, 8191};
    c.dependence = st::Dependence::independent;
    return {std::move(c),
            {{{M::ephemeris_pc_evaluate}, true, {.max_step_s = step}}, {{M::disk}, false}}};
}
/// @brief Compare all four counts to independent transverse disk areas.
/// @param step Requested maximum step.
/// @param missing Withhold C covariance over its entire original block.
void check_transfer(double step, bool missing) {
    auto s = transfer(step);
    if (missing) {
        auto& p = std::get<st::Campaign>(s.source).catalog.back();
        auto oem = std::get<io::Oem>(p.input());
        oem.segments.front().covariances.clear();
        p = st::Product::from_oem(p.metadata(), std::move(oem)).value();
    }
    const auto frozen = st::prepare(std::move(s));
    CHECK(frozen && frozen->duties().size() == 4);
    if (!frozen) return;
    st::Workspace w;
    const auto out = st::execute(*frozen, w);
    CHECK(out && out->geometry.size() == 4 && out->rows.size() == 7);
    if (!out) return;
    CHECK(out->complete() != missing && out->expected == 4 && out->incomplete == (missing ? 2 : 0));
    CHECK(w.geometry_calls == 4 && w.rate_calls == 4);
    CHECK(out->reconciles(*frozen));
    if (out->rows.size() == 7 && out->geometry.size() == 4) {
        const auto& count = out->rows[0];
        CHECK(std::get<st::ExpectedEntryCount>(count.measurement().value()).value > .5);
        CHECK(!count.disk_point());
        const st::CollisionProbability cut{.5};
        const auto first = out->rows[1].disk_point().value();
        const auto second = out->rows[2].disk_point().value();
        CHECK(!st::assess(cut, std::array{first})->high_point);
        CHECK(!st::assess(cut, std::array{first, second}));
        if (!missing) CHECK(!st::assess(cut, std::array{first, out->rows[6].disk_point().value()}));
        const auto rejects = [&](auto mutate) {
            auto bad = *out;
            mutate(bad);
            CHECK(!bad.reconciles(*frozen));
        };
        rejects([](auto& x) { x.rows.front().history.reset(); });
        rejects([](auto& x) { ++x.expected; });
        rejects([](auto& x) { ++x.incomplete; });
        rejects([](auto& x) { x.geometry.pop_back(); });
        rejects([](auto& x) { x.geometry[1].duty = 0; });
        rejects([](auto& x) { x.geometry[0].visits.clear(); });
        rejects([](auto& x) {
            x.rows.pop_back();
            x.geometry.back().visits.pop_back();
        });
        rejects([](auto& x) { x.rows.front().history->total->nc += .01; });
        rejects([](auto& x) { ++x.rows[1].intervals; });
        rejects([](auto& x) { ++x.rows[1].missing; });
        rejects([](auto& x) { x.rows.erase(x.rows.begin()); });
        rejects([](auto& x) { x.rows.push_back(x.rows.front()); });
        rejects([](auto& x) { x.rows[0].visit = 0; });
        rejects([](auto& x) { x.rows[1].visit.reset(); });
        rejects([](auto& x) { x.rows[1].duty = 1; });
        rejects([](auto& x) { std::swap(x.rows[1], x.rows[2]); });
    }
    unsigned counts = 0, local = 0;
    for (const auto& g : out->geometry) {
        const auto& d = frozen->duties()[g.duty];
        const bool alt = d.scenario == "burn_A", b = d.secondary == "B";
        const auto n = alt ? (b ? 0u : 1u) : (b ? 2u : 0u);
        CHECK(d.primary == "A" && (b || d.secondary == "C") && d.begin == at(0) && d.end == at(4));
        CHECK(g.status == st::Status::computed && g.visits.size() == n);
        if (alt) CHECK(g.associated && g.removed == (b ? 2 : 0) && g.introduced == (b ? 0 : 1));
        for (unsigned i = 0; i < g.visits.size(); ++i) {
            const auto& v = g.visits[i];
            const auto t = at(b ? 1 + 2 * i : 2);
            CHECK(v.confirmed && v.minimum && v.minimum->earliest() <= t &&
                  t <= v.minimum->latest());
        }
    }
    for (const auto& row : out->rows) {
        const auto& d = frozen->duties()[row.duty];
        const auto n = out->geometry.at(row.duty).visits.size();
        if (row.ordinal == 1) {
            ++local;
            CHECK(row.visit && row.quantity() == st::Quantity::plane_pc);
            if (!missing || d.secondary == "B")
                CHECK(row.disk_point() &&
                      std::abs(row.disk_point()->probability.value - center) <= 1e-12 * center);
            continue;
        }
        ++counts;
        CHECK(!row.visit && row.quantity() == st::Quantity::expected_inward_entries &&
              row.intervals == 4);
        if (missing && d.secondary == "C") {
            CHECK(!row.measurement() && row.missing == 4 &&
                  row.status() == st::Status::missing_covariance);
            continue;
        }
        CHECK(row.history && row.history->total && !row.history->total->pc &&
              !row.history->pc_independent);
        const auto count = std::get<st::ExpectedEntryCount>(row.measurement().value()).value;
        CHECK(std::isfinite(count) && count >= 0 && row.missing == 0 &&
              (n ? std::abs(count - n * center) <= 1.e-6 : count < 1.e-12));
        std::printf("%s %s-%s step=%g visits=%zu count=%.16g\n", d.scenario.c_str(),
                    d.primary.c_str(), d.secondary.c_str(), step, n, count);
    }
    CHECK(counts == 4 && local == 3);
}
/// @brief Two centered passages can produce more than one expected inward entry.
void repeated_entries() {
    auto spec = transfer(1.e-5);
    auto& c = std::get<st::Campaign>(spec.source);
    c.catalog.pop_back();
    c.scenarios.pop_back();
    c.radius_m = 2.;
    const auto prepared = st::prepare(std::move(spec));
    CHECK(prepared);
    if (!prepared) return;
    st::Workspace work;
    const auto run = st::execute(*prepared, work);
    CHECK(run && run->complete() && run->rows.size() == 3);
    if (!run || run->rows.empty()) return;
    const auto& total = run->rows.front();
    const auto scalar = total.measurement();
    const auto* count = scalar ? std::get_if<st::ExpectedEntryCount>(&*scalar) : nullptr;
    CHECK(count && count->value > 1. && std::abs(count->value + 2. * std::expm1(-2.)) <= 1.e-6);
    CHECK(!total.disk_point() && total.quantity() == st::Quantity::expected_inward_entries);
}

/// @brief Declare permitted independent executions without reading the scenario list.
/// @return Required product digests, joint execution and both single-object outcomes.
st::ExecutionRoster executions() {
    const st::ProductRef a{1, 2, digest::sha256("A2")}, b{2, 2, digest::sha256("B2")};
    return {1,
            at(0),
            at(0),
            at(4),
            {{"coast",
              st::Role::nominal,
              "",
              {},
              {{3, 1, digest::sha256("C1")},
               {1, 1, digest::sha256("A1")},
               {2, 1, digest::sha256("B1")}}},
             {"both", st::Role::candidate, "coast", {3}, {b, a}},
             {"burn_A", st::Role::candidate, "coast", {1}, {a}},
             {"burn_B", st::Role::candidate, "coast", {2}, {b}}}};
}

/// @brief Prove simultaneous A and B changes require their own pair and comparison set.
void multi() {
    auto s = transfer(1e-5);
    auto& c = std::get<st::Campaign>(s.source);
    c.scenarios.push_back({"burn_B", st::Role::candidate, "coast", {product('B', true)}, {2}});
    c.scenarios.push_back(
        {"both", st::Role::candidate, "coast", {product('A', true), product('B', true)}, {3}});
    const auto frozen = st::prepare(s);
    CHECK(frozen && frozen->duties().size() == 10);
    if (!frozen) return;
    st::Workspace w;
    const auto result = st::execute(*frozen, w);
    CHECK(result && result->geometry.size() == 10);
    unsigned compared = 0;
    if (result)
        for (const auto& g : result->geometry) {
            const auto& d = frozen->duties()[g.duty];
            if (d.primary == "A" && d.secondary == "B") {
                ++compared;
                CHECK(g.visits.size() == ((d.scenario == "both" || d.scenario == "coast") ? 2 : 0));
            }
        }
    CHECK(compared == 4);
    c.required_executions = executions();
    const auto bound = st::prepare(s);
    CHECK(bound && bound->duties().size() == 10);
    const auto rejects = [&](auto change) {
        auto copy = s;
        auto& input = std::get<st::Campaign>(copy.source);
        change(input, *input.required_executions);
        CHECK(st::prepare(std::move(copy)) == std::unexpected(st::Error::inconsistent_inventory));
    };
    rejects([](auto& x, auto&) { x.scenarios.pop_back(); });
    rejects([](auto& x, auto&) { x.scenarios.erase(x.scenarios.begin() + 1); });
    rejects([](auto& x, auto&) { x.scenarios.back().overlay.pop_back(); });
    rejects([](auto&, auto& r) { r.cases.pop_back(); });
    rejects([](auto&, auto& r) { r.cases.back() = r.cases[1]; });
    rejects([](auto&, auto& r) { r.cases[1].products[0] = r.cases[1].products[1]; });
    rejects([](auto&, auto& r) { r.cases[1].products[0].revision = 1; });
    rejects([](auto&, auto& r) { r.cases[0].products[0].source = {}; });
    rejects([](auto&, auto& r) { r.cases[1].parent = "burn_A"; });
    rejects([](auto&, auto& r) { r.cases[1].role = st::Role::dispersion; });
    rejects([](auto&, auto& r) { r.cases[1].maneuver_history = {2}; });
    rejects([](auto&, auto& r) { ++r.cutoff.tai_ns; });
    rejects([](auto&, auto& r) { --r.end.tai_ns; });
    rejects([](auto&, auto& r) { ++r.begin.tai_ns; });
    rejects([](auto&, auto& r) { r.protected_id = 2; });
    // The inherited A replacement remains part of this partial execution.
    auto stress = s;
    auto& variants = std::get<st::Campaign>(stress.source);
    variants.scenarios.push_back(
        {"partial", st::Role::dispersion, "burn_A", {product('B', true)}, {4}});
    auto& allowed = variants.required_executions->cases;
    allowed.push_back({"partial", st::Role::dispersion, "burn_A", {4}, allowed[1].products});
    const auto full = st::prepare(stress);
    CHECK(full && full->duties().size() == 14);
    allowed.back().products.pop_back();
    CHECK(st::prepare(stress) == std::unexpected(st::Error::inconsistent_inventory));
    c.required_executions.reset();
    // B changes on the baseline while the immutable joint case remains as submitted.
    auto revised = s;
    auto& refreshed = std::get<st::Campaign>(revised.source);
    CHECK(amend(refreshed.catalog[1], [](st::ProductMetadata& record) {
        record.revision = 3;
        record.source = digest::sha256("replacement B");
    }));
    CHECK(st::prepare(revised) == std::unexpected(st::Error::invalid_lineage));
    // Advance both B replacements and check the changed dependency independently.
    for (auto& branch : refreshed.scenarios)
        for (auto& replacement : branch.overlay)
            if (replacement->id == 2)
                CHECK(amend(replacement, [](st::ProductMetadata& record) { record.revision = 4; }));
    const auto fresh = st::prepare(revised);
    CHECK(fresh && fresh->duties().size() == 10);
    if (fresh)
        for (std::size_t i = 0; i < 10; ++i) {
            const auto& duty = fresh->duties()[i];
            const bool changed = duty.primary == "B" || duty.secondary == "B";
            CHECK(changed != (duty.identity == frozen->duties()[i].identity));
        }
    // A canceled revision is not a product. The factory rejects the edit and the study
    // keeps the revision it was given.
    CHECK(amend(c.scenarios.back().overlay.back(), [](st::ProductMetadata& record) {
              record.canceled = true;
          }) == std::unexpected(st::Error::unavailable_revision));
    CHECK(!c.scenarios.back().overlay.back()->canceled && st::prepare(s));
}
/// @brief Reject invalid histories before execution, preserving identified coverage faults.
void guard() {
    auto s = transfer(1e-5);
    auto& c = std::get<st::Campaign>(s.source);
    auto& alternative = c.scenarios.back();
    alternative.role = static_cast<st::Role>(200);
    CHECK(st::prepare(s) == std::unexpected(st::Error::invalid_lineage));
    alternative.role = st::Role::candidate;
    c.dependence = static_cast<st::Dependence>(200);
    CHECK(st::prepare(s) == std::unexpected(st::Error::invalid_input));
    c.dependence = st::Dependence::independent;
    CHECK(amend(alternative.overlay.front(),
                [](st::ProductMetadata& record) { record.created = Instant{at(0).tai_ns - 1}; }));
    CHECK(st::prepare(s) == std::unexpected(st::Error::invalid_lineage));
    CHECK(amend(alternative.overlay.front(),
                [](st::ProductMetadata& record) { record.created = at(0); }));
    // A replacement requires its own trajectory. A history alone cannot create a path.
    auto empty = s;
    std::get<st::Campaign>(empty.source).scenarios.back().overlay.clear();
    CHECK(st::prepare(empty) == std::unexpected(st::Error::invalid_lineage));
    // One error source cannot be both integrated into the covariance and sampled.
    CHECK(amend(c.catalog.front(), [](st::ProductMetadata& record) {
              record.marginalized = {"burn"};
              record.perturbed = {"burn"};
          }) == std::unexpected(st::Error::duplicate_uncertainty));
    CHECK(amend(c.catalog.front(),
                [](st::ProductMetadata& record) { record.marginalized = {"burn"}; }));
    c.dependence = st::Dependence::correlated;
    const auto f = st::prepare(s);
    CHECK(f.has_value());
    st::Workspace w;
    if (f) {
        auto r = st::execute(*f, w);
        CHECK(r && !r->complete() && w.rate_calls == 0 &&
              r->rows.front().status() == st::Status::unsupported_dependence);
    }
}
/// @brief Reject a relabeled arbitrary alternative without measured command lineage.
void execution_lineage() {
    auto s = transfer(1.e-5);
    auto& c = std::get<st::Campaign>(s.source);
    auto actual = product('A');
    CHECK(amend(actual, [](st::ProductMetadata& record) {
        record.revision = 3;
        record.source = digest::sha256("reconstructed A");
    }));
    c.scenarios.push_back({"flown", st::Role::reconstruction, "burn_A", {actual}, {9}});
    CHECK(st::prepare(s) == std::unexpected(st::Error::invalid_lineage));
    c.workflow = st::Workflow::post_execution;
    CHECK(st::prepare(s) == std::unexpected(st::Error::invalid_lineage));
    c.scenarios.back().execution = st::Execution{1, 29, at(0), at(0), at(0), at(5), {1}, {8}, true};
    const auto prepared = st::prepare(s);
    CHECK(prepared && prepared->duties().size() == 6);
    if (prepared) {
        st::Workspace w;
        auto results = st::execute(*prepared, w);
        CHECK(results && results->complete() && results->geometry.size() == 6 &&
              results->geometry[4].introduced == 2 && results->geometry[5].removed == 1);
        CHECK(w.geometry_calls == 6 && w.rate_calls == 6 && w.pair_views == 12 &&
              w.generated_calls == 0 && w.imported_calls == 0);
    }
    auto rejects = [&](auto mutate) {
        auto next = s;
        mutate(std::get<st::Campaign>(next.source));
        CHECK(st::prepare(std::move(next)) == std::unexpected(st::Error::invalid_lineage));
    };
    rejects([](auto& x) { x.scenarios.back().execution->trusted = false; });
    rejects([](auto& x) { x.scenarios.back().execution->object = 2; });
    rejects([](auto& x) { x.scenarios.back().execution->command = 0; });
    rejects([](auto& x) { x.scenarios.back().execution->plan = {3}; });
    rejects([](auto& x) { x.scenarios.back().execution->measurement = {}; });
    rejects([](auto& x) { x.scenarios.back().execution->expires = x.cutoff; });
    rejects([](auto& x) { --x.scenarios.back().execution->epoch.tai_ns; });
    rejects([](auto& x) { ++x.scenarios.back().execution->epoch.tai_ns; });
    rejects([](auto& x) { ++x.scenarios.back().execution->received.tai_ns; });
    rejects([](auto& x) { x.scenarios.pop_back(); });
    rejects([](auto& x) { x.workflow = st::Workflow::pre_execution; });
    c.workflow = st::Workflow::historical_replay;
    CHECK(st::prepare(s));
    c.scenarios.back().execution->measurement = {6};
    const auto changed = st::prepare(s);
    CHECK(prepared && changed &&
          prepared->duties().back().identity != changed->duties().back().identity);
}
/// @brief Keep stale products and local-only diagnostics from completing a campaign.
void bindings() {
    const auto baseline = transfer(1.e-5);
    const auto original = st::prepare(baseline);
    CHECK(original.has_value());
    if (!original) return;
    for (int i = 0; i < 9; ++i) {
        auto test = baseline;
        auto& c = std::get<st::Campaign>(test.source);
        auto& p = c.catalog.front();
        if (i == 0 || i == 1) {
            auto oem = std::get<io::Oem>(p.input());
            oem.raw = "wrong archive bytes";
            // A record must name the bytes it archives, so a product whose source digest
            // disagrees with its bytes cannot exist.
            CHECK(st::Product::from_oem(p.metadata(), oem) ==
                  std::unexpected(st::Error::invalid_inventory));
            if (i == 1) continue;
            auto record = p.metadata();
            record.source = digest::sha256(oem.raw);
            p = st::Product::from_oem(std::move(record), std::move(oem)).value();
            CHECK(!st::prepare(test));
        } else if (i == 2) {
            auto oem = std::get<io::Oem>(p.input());
            oem.header.creation_date = {day0, 3ms};
            oem.header.originator = "PROVIDER";
            p = st::Product::from_oem(p.metadata(), std::move(oem)).value();
            const auto rejected = st::prepare(test);
            CHECK(rejected == std::unexpected(st::Error::unavailable_revision));
            // The error names the product, its time and the field that contradicts the record.
            CHECK(!rejected && rejected.error().reason == st::Error::unavailable_revision &&
                  rejected.error().object == p->id && rejected.error().epoch == at(3) &&
                  rejected.error().input == "oem.creation_date");
        } else if (i == 3 || i == 4) {
            test.methods[i == 3 ? 0 : 1].required = false;
            test.methods.erase(test.methods.begin() + (i == 3 ? 0 : 1));
            if (i == 3)
                CHECK(st::prepare(test) == std::unexpected(st::Error::wrong_input));
            else
                CHECK(st::prepare(test).has_value());
        } else {
            CHECK(amend(p, [i](st::ProductMetadata& record) {
                if (i == 5) record.conditioning = "independent OD revision";
                if (i == 6) record.expires = at(8);
                if (i == 8) record.marginalized = {"execution"};
            }));
            if (i == 7) c.cutoff = at(1);
            const auto next = st::prepare(test);
            CHECK(next && next->duties().front().identity != original->duties().front().identity);
        }
    }
}
/// @brief Keep the unaffected pair when an entire source or a single support interval fails.
void degraded() {
    for (int i = 0; i < 4; ++i) {
        auto s = transfer(1.e-5);
        auto& c = std::get<st::Campaign>(s.source);
        auto& p = c.catalog.back();
        auto oem = std::get<io::Oem>(p.input());
        auto& block = oem.segments.front();
        if (i == 0) block.samples.erase(block.samples.begin() + 2);
        if (i == 1) block.frame = static_cast<io::Frame>(99);
        auto record = p.metadata();
        if (i == 2) record.expires = c.window.end;
        if (i == 3) c.dependence = st::Dependence::unknown;
        p = st::Product::from_oem(std::move(record), std::move(oem)).value();
        const auto frozen = st::prepare(std::move(s));
        CHECK(frozen.has_value());
        if (!frozen) continue;
        st::Workspace w;
        const auto out = st::execute(*frozen, w);
        CHECK(out && !out->complete() && out->geometry.size() == 4);
        unsigned tested = 0;
        if (out)
            for (const auto& r : out->rows) {
                if (r.visit) continue;
                ++tested;
                const bool c_pair = frozen->duties()[r.duty].secondary == "C";
                if (i == 3)
                    CHECK(!r.measurement() && r.status() == st::Status::unsupported_dependence);
                else if (c_pair)
                    CHECK(!r.measurement() && r.status() != st::Status::computed);
                else
                    CHECK(r.measurement() && r.status() == st::Status::computed);
            }
        CHECK(tested == 4);
    }
}
/// @brief Reuse a frozen campaign concurrently with independent mutable workspaces.
void lifetime() {
    const auto frozen = st::prepare(transfer(1.e-5));
    CHECK(frozen.has_value());
    if (!frozen) return;
    const auto compute = [&] {
        st::Workspace w;
        return st::execute(*frozen, w);
    };
    auto other = std::async(std::launch::async, compute);
    const auto a = compute(), b = other.get();
    CHECK(a && b && a->complete() && b->complete() && a->rows.size() == b->rows.size());
    if (!a || !b || a->rows.size() != b->rows.size()) return;
    for (std::size_t i = 0; i < a->rows.size(); ++i) {
        const auto& x = a->rows[i];
        const auto& y = b->rows[i];
        CHECK(x.ordinal == y.ordinal && x.duty == y.duty && x.visit == y.visit &&
              x.quantity() == y.quantity() && x.status() == y.status() &&
              x.measurement() == y.measurement() && x.intervals == y.intervals &&
              x.missing == y.missing);
    }
}
/// @brief Check deterministic comparisons and transaction failures on a plane with no event.
void plane() {
    const auto f = st::prepare({st::Plane{{{0., 0.}, 100., 0., 100.}, 10.},
                                {{{M::disk}}, {{M::elrod}}, {{M::foster_circle}}, {{M::disk}}}});
    CHECK(f && f->duties().empty());
    if (!f) return;
    for (int i = 0; i < 2; ++i) {
        st::Workspace w;
        const auto r = st::execute(*f, w);
        CHECK(r && r->complete() && r->rows.size() == 4 && w.plane_calls == 4);
        if (r)
            for (std::size_t j = 0; j < r->rows.size(); ++j) {
                const auto& row = r->rows[j];
                CHECK(row.ordinal == j && row.disk_point() &&
                      std::abs(row.disk_point()->probability.value - center) <= center * 1.e-12);
            }
        if (r && r->rows.size() == 4) {
            CHECK(r->reconciles(*f));
            const auto copy = *f;
            CHECK(r->reconciles(copy));
            auto spec = f->spec();
            spec.methods[0].request.method = M::principal_square;
            const auto square = st::prepare(spec).value();
            CHECK(!r->reconciles(square));
            spec = f->spec();
            std::get<st::Plane>(spec.source).radius_m = 9.;
            const auto smaller = st::prepare(spec).value();
            CHECK(!r->reconciles(smaller));
            auto edited = *r;
            edited.rows[0].plane.reset();
            CHECK(!edited.reconciles(*f));
            edited = *r;
            edited.rows[0].plane->request.method = M::principal_square;
            CHECK(!edited.reconciles(*f));
            edited = *r;
            edited.rows[1].plane->request.options = pc::ElrodOptions{.order = 128};
            CHECK(!edited.reconciles(*f));
            edited = *r;
            edited.rows[0].plane->outcome = edited.rows[1].plane->outcome;
            CHECK(!edited.reconciles(*f));
            edited = *r;
            std::get<pc::Estimate>(*edited.rows[0].plane->outcome).probability = 0.;
            CHECK(!edited.reconciles(*f));
            edited = *r;
            edited.rows[0] = st::execute(smaller, w).value().rows[0];
            CHECK(!edited.reconciles(*f));
            auto repeated = *r;
            repeated.rows.back().ordinal = repeated.rows.front().ordinal;
            CHECK(!repeated.reconciles(*f));
        }
        CHECK(st::execute(*f, w, [](const auto&) { return false; }) ==
              std::unexpected(st::Error::sink_failure));
    }
}
/// @brief Verify that a transaction can reject a row or publication without leaving a committed
/// run.
void streaming() {
    struct Recorder final : st::ResultWriter {
        std::size_t rows{}, rollbacks{}, commits{}; ///< Calls on the transaction.
        int stop{}; ///< Reject row, reject commit, throw on row or accept the complete stream.
        /// @brief Check ordering and stop on the second attempt if requested.
        bool stage(st::Row&& row, const st::Visit* visit) override {
            CHECK(!visit && row.ordinal == rows && row.disk_point() &&
                  std::abs(row.disk_point()->probability.value - center) <= center * 1.e-12);
            ++rows;
            if (rows == 2 && stop == 3) throw 42;
            return rows != 2 || stop != 1;
        }
        /// @brief Publish only after all methods have run.
        bool commit(const st::StreamSummary& report, std::vector<st::Geometry>&& geometry,
                    const st::Workspace& work) override {
            ++commits;
            CHECK(geometry.empty() && rows == 3 && report.attempts == rows &&
                  report.expected == 2 && report.complete() && work.plane_calls == rows);
            return stop != 2;
        }
        /// @brief Count rollbacks without depending on a destructor.
        void rollback() noexcept override { ++rollbacks; }
    };
    const auto f = st::prepare({st::Plane{{{0., 0.}, 100., 0., 100.}, 10.},
                                {{{M::disk}}, {{M::elrod}, false}, {{M::disk}}}});
    CHECK(f.has_value());
    if (!f) return;
    st::Workspace work;
    for (int stop : {1, 2, 3, 0}) {
        Recorder writer;
        writer.stop = stop;
        try {
            const auto report = st::execute_streaming(*f, work, writer);
            CHECK(stop != 3);
            if (!stop)
                CHECK(report && report->attempts == 3 && report->complete());
            else
                CHECK(report == std::unexpected(st::Error::sink_failure));
        } catch (int code) {
            CHECK(stop == 3 && code == 42);
        }
        const bool early = stop == 1 || stop == 3;
        CHECK(writer.rows == (early ? 2 : 3) && writer.commits == (early ? 0 : 1));
        CHECK(writer.rollbacks == (stop ? 1 : 0) && work.plane_calls == writer.rows);
    }
}
} // namespace
/// @brief Execute the independently constructed native study fixtures.
/// @return Failure if any named assertion did not hold.
int main() {
    subcase("study.execution", [] {
        execution_lineage();
        bindings();
    });
    subcase("study.lifetime", lifetime);
    subcase("study.plane", plane);
    subcase("study.streaming", streaming);
    subcase("study.repeat", [] {
        guard();
        repeated_entries();
        check_transfer(1.e-5, false);
    });
    subcase("study.transfer", [] { check_transfer(5.e-6, false); });
    subcase("study.missing", [] {
        degraded();
        check_transfer(1.e-5, true);
    });
    subcase("study.multi", multi);
    return finish();
}
