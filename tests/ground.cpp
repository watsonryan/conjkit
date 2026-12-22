/**
 * @file ground.cpp
 * @brief Check independent event labels, dispatch faults and conservative end-to-end disposition.
 * @author Watson
 */
#include <conjkit/io/trajectory.hpp>
#include "examples/ground_cases.hpp"
#include "reporting/check.hpp"
#include <cmath>
#include <fstream>
#include <iterator>
using namespace ground_cases;

namespace {
/// @brief Synthetic tangential crossings about a shared nominal knot.
enum class Passage {
    single,   ///< Strictly increasing tangential position with smooth interpolation.
    repeated, ///< Three distinct equal minima within one cubic interval.
    corner    ///< Two minima separated by a change in chord slope at the knot.
};

/// @brief Compare a regular passage with repeated equal minima inside one refinement interval.
/// @param bytes Public CDM template, with closest approach at the first crossing.
/// @param passage Motion on the samples around the reported TCA.
/// @param tolerance Maximum duration of one unresolved refinement cell, in seconds.
/// @return Complete ground replay with a single independently labeled encounter.
std::expected<ground::Result, ground::Failure> close_passes(const std::string& bytes,
                                                            Passage passage, double tolerance) {
    constexpr Instant begin{epoch - 10000000}, end{epoch + 10000000}, now{epoch - 1000000000},
        expires{epoch + 1000000000};
    const bool repeated = passage == Passage::repeated;
    const bool corner = passage == Passage::corner;
    const auto model = digest::sha256("exact interpolation with 1 us source interval");
    // Relative tangential motion over the central microsecond is either 0.015 u
    // or 0.015 u (1-u) (1-2u) m up to sign. In the second case the distance
    // equals its minimum at 0, 500 and 1000 ns, with strictly larger values
    // between them. All three lie inside a single continuous volume visit.
    auto object = [&](int id, int radial) {
        io::Oem body{};
        body.header = {{2024y / February / 28, 90s}, "CONJKIT", {}, {}};
        body.object_id = id == 1 ? "2024-001A" : "2024-001B";
        auto& block = body.segments.emplace_back();
        block.frame = io::Frame::gcrf;
        block.interpolation = corner ? "LINEAR" : "HERMITE";
        block.degree = corner ? 1 : 3;
        const double speed = id == 1 ? 7500. : -7500.;
        for (auto ns : {-10000000, 0, 1000, 10000000}) {
            const auto label = io::Utc{2024y / February / 29, 1s + nanoseconds(ns)};
            const double y = speed * (ns - (repeated && ns > 0 ? 1000 : 0)) * 1.e-9;
            // The linear alternative has squared range
            // (250 - 0.3 |t|)^2 + (15000 t)^2, with two minima near ±333 ns.
            const double x = radial - (corner && id == 2 ? .3 * std::abs(ns) * 1.e-9 : 0.);
            block.samples.push_back({label, {{x, y, 0.}, {0., speed, 0.}}});
        }
        block.start = block.samples.front().epoch;
        block.stop = block.samples.back().epoch;
        return body;
    };
    const auto secondary = object(2, 7000250);
    auto scenario = [&](int radial, std::uint64_t revision) {
        const auto primary = object(1, radial);
        const schedule::ErrorBounds exact{0., 0.};
        const std::array tracks{trajectory::Source{primary, 1, revision, {}, exact, model},
                                trajectory::Source{secondary, 2, 1, {}, exact, model}};
        return trajectory::normalize(tracks, table, {begin, end, io::Frame::gcrf, 10ms, 3}).value();
    };
    const auto nominal = scenario(7000000, 1), proposal = scenario(6998500, 2),
               spread = scenario(6998501, 3), reconstructed = scenario(6998500, 4);
    using enum rescreen::Role;
    const std::array required{
        rescreen::RequiredTrajectory{2, candidate, {}, proposal.identity()},
        rescreen::RequiredTrajectory{3, dispersion, 2, spread.identity()},
        rescreen::RequiredTrajectory{4, reconstruction, 2, reconstructed.identity()}};
    const std::array variants{rescreen::Replacement{2, proposal}, rescreen::Replacement{3, spread},
                              rescreen::Replacement{4, reconstructed}};
    const auto source = message(bytes, {}, 250);
    const auto population = digest::sha256("two objects and event 501");
    manifest::Run snapshot{now, expires, {}};
    for (unsigned k = 1; k <= unsigned(manifest::Kind::policy); ++k) {
        const auto family = manifest::Kind(k);
        auto hash = model;
        if (family == manifest::Kind::catalog) hash = population;
        if (family == manifest::Kind::ephemeris) hash = nominal.identity();
        if (family == manifest::Kind::covariance) hash = digest::sha256(source);
        snapshot.inputs.push_back({family, 1, 0, now, begin, end, hash});
    }
    const auto profile = ReportingProfile::near_earth_v17(Service::basic, Source::hac);
    const std::array messages{ground::Delivery{71,
                                               7,
                                               source,
                                               {{1, 2, 42, 1, {}, now, true, false, false},
                                                ScreenEvidence{profile, Match::yes},
                                                now,
                                                37s,
                                                37s},
                                               profile}};
    const screen::Sphere sphere{400.};
    const std::vector<std::optional<schedule::Sweep>> volumes(3, schedule::Sweep{sphere, sphere});
    const std::array duties{ground::Duty{2, 501}};
    ground::Request request{snapshot, {nominal, volumes, model, {tolerance, 40, 4095}, 1},
                            duties,   1,
                            required, variants,
                            messages, 71,
                            table,    {encounter::Independent{}, {1.e-4}, 1.e-6, expires},
                            1};
    request.policy.enclosure_provenance = digest::sha256("Gaussian radial tail");
    // The synthetic CDM specifies independent position and velocity errors.
    request.policy.velocity_check = multistep::VelocityCheck::diagonal;
    freeze(snapshot, request);
    const auto index = ground::prepare(request);
    if (!index) return std::unexpected(index.error());
    std::vector<evidence::Record> bounds;
    // The radial separation of at least 249 m suffices for the
    // independent Gaussian bound, even when the tangential curve turns.
    for (unsigned id = 1; id <= 4; ++id) {
        auto scope = index->scope(501, id);
        if (!scope) return std::unexpected(scope.error());
        bounds.push_back({*scope, now, expires, digest::sha256("Gaussian radial tail"),
                          evidence::Source::independent, evidence::Status::applicable,
                          Enclosure{0., 1.e-11}});
        bounds.back().created = now;
    }
    // One independent label targets the earliest minimum. The configured width
    // and endpoint limits also admit the nearby solutions.
    const auto first = TcaWindow::point({epoch - (corner ? 333 : 0)});
    const std::array labels{audit::Label{{901, 1, 2, first}, false, false, {}}};
    const std::array links{audit::Link{901, 501}};
    return ground::replay(request, {snapshot,
                                    now,
                                    {now, population},
                                    labels,
                                    {0, 4000, 2000, links},
                                    bounds,
                                    {},
                                    true,
                                    true,
                                    true,
                                    true});
}
} // namespace

/// @brief Verify analytic geometry and receipt chronology independently of the selector.
/// @param argc Program and one source path.
/// @param argv Path to the raw KVN CDM template.
/// @return Nonzero on a missing fixture or failed assertion.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream input(argv[1]);
    const std::string bytes{std::istreambuf_iterator<char>(input), {}};
    if (bytes.empty()) return 2;
    using enum assessment::Priority;
    auto low = run(bytes);
    const auto gated = run(bytes, {.velocity_check = multistep::VelocityCheck::diagonal_and_cross});
    CHECK(gated && gated->calculation.quality_stop && !gated->ready_for_review() &&
          gated->calculation.trace.pc && !gated->calculation.trace.integral_attempted);
    CHECK(gated && low && gated->local.scope.run == low->local.scope.run &&
          gated->local.scope.model != low->local.scope.model);
    CHECK(low && low->assessment.priority == monitor && low->ready_for_review());
    if (!low) {
        std::fprintf(stderr, "execution failure %d\n", int(low.error().reason));
        return 1;
    }
    CHECK(low->campaign.nominal.coverage.total == 4 && low->campaign.nominal.coverage.hits == 2 &&
          low->campaign.nominal.coverage.outside == 2);
    CHECK(low->local.scope.event == 501 && low->local.scope.scenario == 1 && low->local.requested &&
          low->local.requested->scope.method == sequence::Code::independent_enclosure &&
          low->local.requested->scope.begin.tai_ns == epoch - 10000000 &&
          low->local.requested->scope.end.tai_ns == epoch + 10000000);
    CHECK(low->local.scope.support == sequence::Support::plane &&
          low->local.scope.predicate == evidence::Predicate::plane &&
          low->local.scope.origin == Instant{epoch} && low->local.scope.pieces.empty());
    CHECK(low->local.scope.run == low->campaign.manifest &&
          low->local.scope.method == sequence::Code::plane && low->calculation.trace.pc &&
          *low->calculation.trace.pc < 1.e-11 && !low->calculation.trace.review);
    CHECK(low->audit.strict && low->audit.complete() && low->audit.expected == 1 &&
          low->audit.matched == 1 && low->audit.worst_endpoint_ns <= 2000 &&
          !low->audit.false_clearances);
    CHECK(low->observation.event.time.earliest().tai_ns <= epoch &&
          low->observation.event.time.latest().tai_ns >= epoch);
    CHECK(low->support.size() == 8 && low->secondaries.size() == 2 && low->unassessed == 0);
    for (const auto& record : low->support) {
        CHECK(record.scope.method == sequence::Code::independent_enclosure &&
              record.scope.predicate == evidence::Predicate::overlap &&
              evidence::bound(record.scope, record, record.received));
        auto old = record;
        old.scope.method = sequence::Code::plane;
        CHECK(!evidence::bound(record.scope, old, record.received) &&
              !evidence::bound(old.scope, old, record.received));
    }
    for (const auto& s : low->secondaries)
        CHECK(s.findings.assessed == 3 && s.findings.ready_for_review());
    auto high = run(bytes, {.high = true});
    CHECK(high && high->assessment.priority == plan && high->calculation.trace.pc &&
          *high->calculation.trace.pc > 1.e-4 && high->assessment.probability == Match::yes);
    CHECK(high && high->audit.complete() && high->ready_for_review());
    auto conflict = run(bytes, {.high = true, .opposite = true});
    CHECK(conflict && conflict->assessment.priority == plan && !conflict->ready_for_review());
    auto uncertain = run(bytes, {.ambiguous = true});
    CHECK(uncertain && uncertain->assessment.priority == review &&
          uncertain->audit.unresolved == 1 && !uncertain->ready_for_review());
    auto alert = run(bytes, {.emergency = true});
    CHECK(alert && alert->assessment.observed_emergency && alert->assessment.priority == plan &&
          alert->audit.responses.size() == 1 && alert->audit.responses[0].timely &&
          alert->ready_for_review());
    auto early = run(bytes, {.emergency = true, .premature = true});
    CHECK(early && early->audit.invalid_attempts == 1 && early->audit.late == 1 &&
          !early->ready_for_review());
    auto correction = run(bytes, {.corrected = true, .duplicate = true, .reorder = true});
    CHECK(correction && correction->history.rows.size() == 3 &&
          correction->history.rows[0].superseded && correction->history.rows[1].duplicate &&
          correction->history.rows[2].duplicate);
    CHECK(correction && correction->ready_for_review() &&
          correction->assessment.priority == monitor &&
          correction->local.scope.run != low->local.scope.run);
    auto adverse = run(bytes, {.adverse = true});
    CHECK(adverse && adverse->secondaries[1].findings.new_risk == 3 &&
          !adverse->ready_for_review());
    auto stale = run(bytes, {.stale = true});
    CHECK(stale && stale->currency == manifest::Change::dependencies && !stale->ready_for_review());
    auto missing = run(bytes, {.missing = true});
    CHECK(missing && missing->unassessed == 1 && missing->audit.unassessed == 1 &&
          !missing->ready_for_review());
    auto expired = run(bytes, {.stale_bound = true});
    CHECK(expired && expired->unassessed >= 1 && !expired->ready_for_review());
    auto absent = run(bytes, {.absent = true});
    CHECK(!absent && absent.error() == ground::Error::screening);
    // The inventory check refuses a missing alternative itself, so no component is at fault.
    CHECK(!absent && std::holds_alternative<std::monostate>(absent.error().cause) &&
          ground::cause_name(absent.error()).empty());
    // A superseded message that does not parse stops the message stage, and the failure
    // keeps the line and the diagnostic of the parser.
    const auto rejected = run(bytes, {.corrected = true, .unreadable = true});
    const auto* syntax = rejected ? nullptr : std::get_if<io::ParseError>(&rejected.error().cause);
    CHECK(!rejected && rejected.error() == ground::Error::message && syntax && syntax->line > 0 &&
          !syntax->reason.empty() && ground::cause_name(rejected.error()) == syntax->reason);
    auto recon = run(bytes, {.reconstructed = true});
    CHECK(!recon && recon.error() == ground::Error::screening);
    auto gap = run(bytes, {.gap = true});
    CHECK(gap && gap->campaign.nominal.coverage.missing && !gap->ready_for_review());
    auto limit = run(bytes, {.limited = true});
    CHECK(limit && limit->observation.unresolved && !limit->ready_for_review());
    auto bad = run(bytes, {.wrong_state = true});
    CHECK(!bad && bad.error() == ground::Error::message);
    auto partial = run(bytes, {.damaged = true});
    CHECK(partial && !partial->reconciled && !partial->ready_for_review());
    auto collision = run(bytes, {.alias = true});
    CHECK(!collision && collision.error() == ground::Error::inventory);
    auto later_collision = run(bytes, {.reorder = true, .alias = true});
    CHECK(!later_collision && later_collision.error() == ground::Error::inventory);
    auto canceled = run(bytes, {.late_cancel = true});
    CHECK(canceled && canceled->currency == manifest::Change::dependencies &&
          !canceled->ready_for_review());
    auto old = run(bytes, {.early_bound = true});
    CHECK(old && old->unassessed == 8 && !old->ready_for_review());
    auto straddling = run(bytes, {.emergency = true, .ambiguous = true});
    CHECK(straddling && straddling->assessment.priority == plan &&
          straddling->audit.unresolved == 1 && !straddling->ready_for_review());
    auto deadline = run(bytes, {.emergency = true, .no_deadline = true});
    CHECK(deadline && !deadline->audit.complete() && !deadline->ready_for_review());
    auto unlabeled = run(bytes, {.high = true, .emergency = true, .unlabeled = true});
    CHECK(unlabeled && !unlabeled->audit.complete() && !unlabeled->ready_for_review());
    auto swapped = run(bytes, {.emergency = true, .wrong_role = true});
    CHECK(!swapped && swapped.error() == ground::Error::message);
    auto unrelated = run(bytes, {.emergency = true, .unrelated = true});
    CHECK(unrelated && unrelated->audit.unverified_responses == 1 &&
          !unrelated->ready_for_review());
    auto tampered = run(bytes, {.high = true, .change_notice = true});
    CHECK(tampered && tampered->unassessed == 8 && !tampered->ready_for_review());
    auto extra = run(bytes, {.extra = true});
    CHECK(!extra && extra.error() == ground::Error::evidence);
    auto wrong = run(bytes, {.emergency = true, .crossed = true});
    CHECK(wrong && wrong->audit.invalid_attempts == 1 && !wrong->ready_for_review());
    auto narrow = run(bytes, {.undersized = true});
    CHECK(!narrow && narrow.error() == ground::Error::screening);
    auto hidden = run(bytes, {.high = true, .undersized = true});
    CHECK(!hidden && hidden.error() == ground::Error::screening);
    auto age = run(bytes, {.expired = true});
    auto clipped = run(bytes, {.clipped = true});
    CHECK(!clipped && clipped.error() == ground::Error::message);
    auto displaced = run(bytes, {.off_minimum = true});
    CHECK(displaced && displaced->observation.unresolved && !displaced->ready_for_review());
    CHECK(age && age->currency == manifest::Change::expired && !age->ready_for_review());
    auto inactive = run(bytes, {.emergency = true, .corrected = true, .inactive = true});
    CHECK(inactive && inactive->history.rows.front().expired &&
          inactive->audit.invalid_attempts == 1 && !inactive->ready_for_review());
    for (const Case& c :
         {Case{.width = 2}, Case{.retry = true}, Case{.reorder = true}, Case{.duplicate = true},
          Case{.refine = true}, Case{.shift = 1}, Case{.translate = 100000}}) {
        auto r = run(bytes, c);
        CHECK(r && r->ready_for_review() && r->assessment.priority == monitor &&
              !r->calculation.trace.review &&
              r->calculation.trace.adopted == sequence::Code::plane);
        CHECK(r && r->campaign.nominal.pairs[0].detail.visits.size() == 1 &&
              r->campaign.nominal.pairs[1].detail.visits.empty());
        CHECK(r && r->audit.matched == 1 && r->audit.unnecessary_escalations == 0 &&
              r->audit.unassessed == 0);
        if (!c.refine && !c.shift && !c.translate)
            CHECK(r && r->campaign.identity == low->campaign.identity);
        else
            CHECK(r && r->campaign.identity != low->campaign.identity);
    }
    for (const double tolerance : {1.e-6, 5.e-9}) {
        auto single = close_passes(bytes, Passage::single, tolerance);
        CHECK(single && single->assessment.priority == monitor && single->ready_for_review());
        for (auto type : {Passage::repeated, Passage::corner}) {
            auto multiple = close_passes(bytes, type, tolerance);
            CHECK(multiple && multiple->campaign.complete() && multiple->unassessed == 0 &&
                  multiple->campaign.nominal.pairs.front().detail.visits.size() == 1);
            CHECK(multiple && multiple->observation.unresolved && !multiple->audit.complete() &&
                  !multiple->ready_for_review());
        }
    }
    return finish();
}
