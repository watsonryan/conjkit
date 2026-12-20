/**
 * @file manifest.cpp
 * @brief Check canonical storage, selective invalidation and cutoff discipline.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/manifest.hpp>
#include <algorithm>

using namespace conjkit;
using namespace conjkit::manifest;

namespace {
/// @brief Synthetic inventory with immutable creation and trusted first receipt for every source.
/// @return Active prediction data supporting object 1 and its alternatives against 2 and 3.
Run fixture() {
    Run a{{12}, {90}, {}};
    const auto host = digest::sha256("synthetic archive");
    for (unsigned i = 1; i <= static_cast<unsigned>(Kind::policy); ++i)
        a.inputs.push_back({static_cast<Kind>(i),
                            1,
                            0,
                            {10},
                            {20},
                            {200},
                            digest::sha256("shared"),
                            manifest::Revision{1, {9}, host, true}});
    for (unsigned i = 1; i <= 3; ++i)
        a.inputs.push_back({Kind::ephemeris,
                            i + 1,
                            i,
                            {10},
                            {20},
                            {200},
                            digest::sha256("track"),
                            manifest::Revision{1, {9}, host, true, Role::nominal}});
    a.inputs.push_back({Kind::ephemeris,
                        5,
                        1,
                        {12},
                        {20},
                        {200},
                        digest::sha256("plan"),
                        manifest::Revision{3, {11}, host, true, Role::candidate, 1}});
    return a;
}

/// @brief Exercise independent observation, support, assessment and expiry clocks.
void clocks() {
    auto a = fixture();
    CHECK(admit(a));
    CHECK(check(a, a, {1, 2, TcaWindow::point({50})}, {89}) == Change::current);
    for (int ns : {90, 91})
        CHECK(check(a, a, {1, 2, TcaWindow::point({50})}, {ns}) == Change::expired);
    auto& x = a.inputs.back();
    for (int ns : {11, 12, 13}) {
        x.revision->created = {11};
        x.received = {ns};
        auto ok = admit(a);
        CHECK(ns <= 12 ? ok.has_value() : !ok && ok.error().reason == Error::future);
        x.revision->created = {ns};
        ok = admit(a);
        CHECK(ns <= 12 ? ok.has_value() : !ok && ok.error().reason == Error::future);
    }
    x.received = {11};
    x.revision->created = {12};
    const auto late = admit(a);
    CHECK(!late && late.error().reason == Error::creation_after_receipt &&
          late.error().subject == 1 && late.error().revision == 3);
    x.received = {12};
    x.revision->trusted_receipt = false;
    const auto missing = admit(a);
    CHECK(!missing && missing.error().reason == Error::missing_receipt);
    x.revision.reset();
    CHECK(!admit(a) && !encode(a));
}

/// @brief Check projected cancellation, selective invalidation and canonical revision persistence.
void revision_history() {
    const auto a = fixture();
    const Scope ab{1, 2, TcaWindow::point({50})}, ac{1, 3, TcaWindow::point({50})};
    auto bytes = encode(a);
    CHECK(bytes && bytes->starts_with("conjkit-run-v2\n"));
    if (!bytes) return;
    auto copy = decode(*bytes);
    CHECK(copy && encode(*copy) == bytes);
    auto b = a;
    auto& secondary = b.inputs[b.inputs.size() - 3];
    CHECK(secondary.subject == 2);
    secondary.revision->retired = Retirement{{13}, false};
    CHECK(encode(b) == bytes && admit(b));
    b.cutoff = {13};
    auto canceled = admit(b);
    CHECK(!canceled && canceled.error().reason == Error::inactive);
    CHECK(check(a, b, ab, {13}) == Change::dependencies);
    CHECK(check(a, b, ac, {13}) == Change::current);
    CHECK(check(b, b, ab, {13}) == Change::dependencies);
    CHECK(check(b, b, ac, {13}) == Change::current);
    auto retired = encode(b);
    CHECK(retired && retired != bytes && decode(*retired) && encode(*decode(*retired)) == retired);
    secondary.revision->retired->superseded = true;
    CHECK(encode(b) != retired && check(a, b, ab, {13}) == Change::dependencies);
    secondary.revision->retired.reset();
    CHECK(check(a, b, ab, {13}) == Change::current);
    ++secondary.revision->id;
    CHECK(check(a, b, ab, {13}) == Change::dependencies);
    CHECK(check(a, b, ac, {13}) == Change::current);
    --secondary.revision->id;
    secondary.revision->producer = digest::sha256("different source");
    CHECK(check(a, b, ab, {13}) == Change::dependencies &&
          check(a, b, ac, {13}) == Change::current);
    std::ranges::reverse(b.inputs);
    CHECK(encode(b) && decode(*encode(b)) && encode(*decode(*encode(b))) == encode(b));
}

/// @brief Candidate-only planning needs no reconstruction. Audit records need execution lineage.
void roles() {
    auto a = fixture();
    CHECK(admit(a));
    auto spread = a.inputs.back();
    spread.key = 6;
    spread.revision->id = 4;
    spread.revision->role = Role::dispersion;
    spread.revision->parent = 3;
    a.inputs.push_back(spread);
    auto bad = admit(a);
    CHECK(!bad && bad.error().reason == Error::invalid_lineage && bad.error().revision == 4);
    a.inputs.back().revision->trial = 42;
    CHECK(admit(a));
    auto actual = spread;
    actual.key = 7;
    actual.revision->id = 5;
    actual.revision->role = Role::reconstruction;
    actual.revision->execution = 7;
    a.inputs.push_back(actual);
    bad = admit(a);
    CHECK(!bad && bad.error().reason == Error::invalid_lineage && bad.error().revision == 5);
    auto measurement = actual;
    measurement.kind = Kind::maneuvers;
    measurement.hash = digest::sha256("telemetry");
    measurement.revision =
        manifest::Revision{7, {10}, digest::sha256("sensor"), true, Role::measurement};
    a.inputs.push_back(measurement);
    CHECK(admit(a));
    a.inputs[a.inputs.size() - 2].revision->parent = 4;
    CHECK(!admit(a));
    a.inputs[a.inputs.size() - 2].revision->parent = 3;
    a.inputs.back().revision->created = {12};
    CHECK(!admit(a));
}
} // namespace

/// @brief Check serialization, ordering, expiration and affected object/time intersections.
/// @return Nonzero when an invalid snapshot is accepted or a relevant change is missed.
int main() {
    Run a{{12}, {90}, {}};
    CHECK(!encode(a));
    for (unsigned i = 1; i <= static_cast<unsigned>(Kind::policy); ++i)
        a.inputs.push_back(
            {static_cast<Kind>(i), 1, 0, {10}, {-10}, {200}, digest::sha256("initial")});
    clocks();
    roles();
    revision_history();
    auto base = encode(a);
    CHECK(base && base->starts_with("conjkit-run-v1\n"));
    CHECK(!admit(a));
    CHECK(base);
    if (!base) return 1;
    CHECK(decode(*base));
    CHECK(encode(*decode(*base)) == base);
    std::ranges::reverse(a.inputs);
    CHECK(encode(a) == base);
    CHECK(!decode(*base + "z"));
    for (std::size_t n = 0; n < base->size(); ++n) {
        CHECK(!decode(std::string_view(*base).substr(0, n)));
        auto altered = *base;
        altered[n] ^= 1;
        CHECK(!decode(altered));
    }
    a.inputs.push_back(a.inputs.front());
    CHECK(encode(a) == std::unexpected(Error::duplicate));
    a.inputs.pop_back();
    a.inputs.front().received = {13};
    CHECK(encode(a) == std::unexpected(Error::future));
    a.inputs.front().received = {10};
    a.inputs.push_back({Kind::ephemeris, 2, 14, {11}, {20}, {50}, digest::sha256("one")});
    const Scope event{14, 15, *TcaWindow::between({50}, {72})};
    const auto old = a;
    CHECK(check(old, a, event, {12}) == Change::current);
    CHECK(check(old, a, event, {90}) == Change::expired);
    a.inputs.back().hash = digest::sha256("two");
    CHECK(check(old, a, event, {22}) == Change::dependencies);
    CHECK(check(old, a, {15, 16, event.time}, {22}) == Change::current);
    CHECK(check(old, a, {14, 15, TcaWindow::point({51})}, {22}) == Change::current);
    a.inputs.back().subject = 0;
    CHECK(check(old, a, {15, 16, event.time}, {22}) == Change::dependencies);
    a.inputs.pop_back();
    CHECK(check(old, a, event, {22}) == Change::dependencies);
    a.cutoff = {11};
    CHECK(!check(old, a, event, {22}));
    a = old;
    a.inputs.back().through = {-15};
    CHECK(!check(old, a, event, {22}));
    a = old;
    a.inputs.back().kind = static_cast<Kind>(255);
    CHECK(!encode(a));
    a = old;
    a.inputs.back().hash = {};
    CHECK(!encode(a));
    a = old;
    a.inputs.front().from = {52};
    CHECK(check(old, a, event, {22}) == Change::missing_coverage);
    CHECK(!check(old, old, {14, 14, event.time}, {22}));
    CHECK(!check(old, old, event, {11}));
    return finish();
}
