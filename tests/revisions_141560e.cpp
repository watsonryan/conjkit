/**
 * @file revisions_141560e.cpp
 * @brief Installed regression cases for source clocks, parentage and revision changes.
 * @author Watson
 */
#include <conjkit/io/trajectory.hpp>
#include "examples/ground_cases.hpp"
#include "reporting/subcase.hpp"
#include <fstream>
#include <iterator>

using namespace ground_cases;

namespace {
/// @brief Read the archive record that a refused replay names.
/// @param result Outcome of a replay.
/// @return The record at fault, or null for a success or a failure without one.
const manifest::Issue* record(const std::expected<ground::Result, ground::Failure>& result) {
    return result ? nullptr : std::get_if<manifest::Issue>(&result.error().cause);
}

/// @brief Report the exact offending revision for a future or modified proposal.
/// @param bytes Public CDM template.
void future(const std::string& bytes) {
    const auto ok = run(bytes);
    CHECK(ok && ok->ready_for_review());
    auto late = run(bytes, {.creation = "2024-02-29T00:00:05"});
    CHECK(!late && late.error() == ground::Error::revision);
    const auto* issue = record(late);
    CHECK(issue && issue->reason == manifest::Error::future && issue->subject == 1 &&
          issue->revision == 3 && issue->kind == manifest::Kind::ephemeris);
    CHECK(!late && ground::cause_name(late.error()) == "future");
    auto changed = run(bytes, {.alter_header = true});
    CHECK(!changed && changed.error() == ground::Error::revision);
    issue = record(changed);
    CHECK(issue && issue->reason == manifest::Error::mismatched_product && issue->subject == 1 &&
          issue->revision == 3);
}

/// @brief Check nanosecond cutoff behavior independently of the state support interval.
/// @param bytes Public CDM template.
void clocks(const std::string& bytes) {
    for (auto creation : {"2024-02-28T23:59:59.999999999", "2024-02-29T00:00:00"}) {
        const auto result = run(bytes, {.creation = creation});
        CHECK(result && result->ready_for_review());
    }
    auto late = run(bytes, {.creation = "2024-02-29T00:00:00.000000001"});
    const auto* issue = record(late);
    CHECK(!late && late.error() == ground::Error::revision && issue &&
          issue->reason == manifest::Error::future && issue->revision == 3);
    const auto missing = run(bytes, {.amend = [](manifest::Run& a) {
                                 for (auto& x : a.inputs)
                                     if (x.subject == 3) x.revision->trusted_receipt = false;
                             }});
    issue = record(missing);
    CHECK(!missing && missing.error() == ground::Error::revision && issue &&
          issue->reason == manifest::Error::missing_receipt && issue->subject == 3);
    for (auto kind :
         {manifest::Kind::frames_time, manifest::Kind::screening, manifest::Kind::covariance}) {
        const auto invalid = run(bytes, {.late_family = kind});
        issue = record(invalid);
        CHECK(!invalid && invalid.error() == ground::Error::revision && issue &&
              issue->reason == manifest::Error::future && issue->kind == kind);
    }
    const auto retro = run(bytes, {.retrospective = true});
    CHECK(retro && retro->local.retrospective &&
          retro->local.calculated == Instant{epoch - 999999999});
    const auto early = run(bytes, {.bad_calculation = true});
    CHECK(!early && early.error() == ground::Error::clock);
    // A stage that refuses on its own check carries no component failure.
    CHECK(!early && std::holds_alternative<std::monostate>(early.error().cause) &&
          ground::cause_name(early.error()).empty());
    const auto unsupported = run(bytes, {.future_evidence = true});
    CHECK(unsupported && unsupported->unassessed == 1 && !unsupported->ready_for_review());
    const auto frozen = run(bytes);
    const auto later = run(bytes, {.later_support = true});
    CHECK(frozen && later && later->ready_for_review() &&
          frozen->local.scope == later->local.scope &&
          later->support.size() == frozen->support.size());
    const auto duplicate = run(bytes, {.duplicate_support = true});
    CHECK(!duplicate && duplicate.error() == ground::Error::evidence);
    const auto wrong_radius = run(bytes, {.amend = [](manifest::Run& a) {
                                      for (auto& x : a.inputs)
                                          if (x.kind == manifest::Kind::radius)
                                              x.hash = digest::sha256("unrelated body model");
                                  }});
    issue = record(wrong_radius);
    CHECK(!wrong_radius && wrong_radius.error() == ground::Error::revision && issue &&
          issue->reason == manifest::Error::mismatched_product &&
          issue->kind == manifest::Kind::radius && issue->revision == 1);
}

/// @brief Later cancellations preserve the old calculation but invalidate its review.
/// @param bytes Public CDM template.
void cancellations(const std::string& bytes) {
    const auto initial = run(bytes), later = run(bytes, {.late_cancel = true});
    CHECK(initial && later && initial->campaign.identity == later->campaign.identity &&
          initial->local.scope.run == later->local.scope.run);
    CHECK(later && later->currency == manifest::Change::dependencies && !later->ready_for_review());
    const auto changed = run(bytes, {.new_secondary = true});
    CHECK(changed && changed->currency == manifest::Change::dependencies &&
          changed->campaign.identity == initial->campaign.identity && !changed->ready_for_review());
    const auto retired = run(bytes, {.retire_secondary = true});
    CHECK(initial && retired && retired->campaign.identity == initial->campaign.identity &&
          retired->currency == manifest::Change::dependencies && !retired->ready_for_review());
}

/// @brief Test measured and perturbed products independently of numerical equality.
/// @param bytes Public CDM template.
void roles(const std::string& bytes) {
    const auto same = run(bytes, {.alias_roles = true});
    const auto* issue = record(same);
    CHECK(!same && same.error() == ground::Error::lineage && issue &&
          issue->reason == manifest::Error::invalid_lineage && issue->subject == 1);
    const auto unmeasured = run(bytes, {.amend = [](manifest::Run& a) {
                                    std::erase_if(a.inputs, [](const auto& x) {
                                        return x.revision->role == manifest::Role::measurement;
                                    });
                                }});
    issue = record(unmeasured);
    CHECK(!unmeasured && unmeasured.error() == ground::Error::lineage && issue &&
          issue->reason == manifest::Error::invalid_lineage && issue->revision == 5);
    const auto unperturbed = run(bytes, {.amend = [](manifest::Run& a) {
                                     for (auto& x : a.inputs)
                                         if (x.revision->role == manifest::Role::dispersion)
                                             x.revision->trial = 0;
                                 }});
    issue = record(unperturbed);
    CHECK(!unperturbed && unperturbed.error() == ground::Error::lineage && issue &&
          issue->reason == manifest::Error::invalid_lineage && issue->revision == 4);
    // Both OEMs carry the same raw state and provider header. Their archive lineage differs.
    auto proposal = ledger({}, -1500, 3), reconstructed = ledger({}, -1500, 5);
    CHECK(proposal.tracks()[0].product == reconstructed.tracks()[0].product);
    const auto ok = run(bytes);
    CHECK(ok && ok->ready_for_review());
}

/// @brief An unchanged velocity cannot make a three-kilometer position jump a valid impulse.
void ground_jump() {
    for (auto shift : {0, 3000}) {
        auto a = io::parse_provider_oem_kvn(product(1, 7000000, {})).value();
        a.raw.clear();
        a.segments.push_back(a.segments.front());
        auto& left = a.segments.front();
        auto& right = a.segments.back();
        left.samples.pop_back();
        right.samples.erase(right.samples.begin());
        left.stop = right.start = right.samples.front().epoch;
        for (auto& sample : right.samples)
            sample.state.position_m[0] += shift;
        const std::array burns{Instant{epoch}};
        const std::array tracks{
            trajectory::Source{a, 1, 1, {}, schedule::ErrorBounds{1.e-6, 1.e-6}, {1}, burns}};
        const trajectory::Request request{
            {epoch - 10000000}, {epoch + 10000000}, io::Frame::gcrf, 10ms};
        const auto result = trajectory::normalize(tracks, table, request);
        if (shift) {
            CHECK(!result && result.error() == trajectory::Error::position_discontinuity);
            CHECK(!result && result.error().object == 1 && result.error().epoch == Instant{epoch});
        } else {
            CHECK(result && result->tracks().front().arcs.size() == 2);
        }
    }
}
} // namespace

/// @brief Test complete replay via the public package.
/// @param argc Program and synthetic CDM path.
/// @param argv Fixture location.
/// @return Failure count status.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream input(argv[1]);
    const std::string bytes{std::istreambuf_iterator<char>(input), {}};
    if (bytes.empty()) return 2;
    subcase("f2.future", [&] { future(bytes); });
    subcase("f2.clock", [&] { clocks(bytes); });
    subcase("f2.replay", [&] { cancellations(bytes); });
    subcase("f2.roles", [&] { roles(bytes); });
    subcase("f1.position.ground", ground_jump);
    return finish();
}
