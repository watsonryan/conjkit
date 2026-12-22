/**
 * @file ground_cases.hpp
 * @brief Independent straight-line encounter fixtures for a public installed-package replay.
 * @author Watson
 */
#pragma once
#include <conjkit/ground.hpp>
#include <conjkit/io/trajectory.hpp>
#include <algorithm>
#include <iomanip>
#include <sstream>
#include <stdexcept>

/// @brief Analytically labeled short crossings. Inputs are generated before any screening.
namespace ground_cases {
using namespace conjkit;
using namespace std::chrono;
/// @brief Single known TAI offset for all synthetic dates.
inline constexpr std::array offsets{io::Offset{2024y / February / 28, 37s}};
/// @brief Synthetic time history limited to the study interval.
inline constexpr io::OffsetTable table{offsets, 2024y / March / 1};
/// @brief Independent reference instant of 2024-02-29 00:00:01 UTC.
inline constexpr std::int64_t epoch = 1709164838000000000LL;

/// @brief Changes to a single synthetic replay.
struct Case {
    int horizon_ms{10};    ///< Half-window around the known minimum, divisible by cadence.
    double sphere_m{400.}; ///< Radius of the independent geometric screen.
    bool missing_target{}; ///< Withhold the nominal target enclosure.
    bool high{};           ///< Place object 2 five meters from the primary.
    bool emergency{};      ///< Include a delivered CAN.
    bool ambiguous{};      ///< Supply an interval straddling the planning cut.
    bool adverse{};        ///< Move the primary onto object 3.
    bool corrected{};      ///< Supersede an earlier product at the cutoff.
    bool unreadable{};     ///< Give the superseded message a unit that the parser rejects.
    bool duplicate{};      ///< Add a duplicated delivery.
    bool reorder{};        ///< Reverse message and variant order.
    bool refine{};         ///< Double the number of source intervals.
    bool gap{};            ///< Withhold a volume.
    bool stale{};          ///< Introduce a new dependency after the snapshot.
    bool absent{};         ///< Omit a required dispersion.
    bool missing{};        ///< Withhold the enclosure for object 3.
    bool reconstructed{};  ///< Change the required reconstruction identity.
    bool retry{};          ///< Reconcile an omitted response before review.
    bool damaged{};        ///< Leave one worker response absent.
    bool limited{};        ///< Exhaust the range-refinement budget.
    bool premature{};      ///< Acknowledge before actual delivery.
    bool stale_bound{};    ///< Change a policy after independent evidence was issued.
    bool wrong_state{};    ///< Shift the CDM without updating the OEM.
    bool opposite{};       ///< Supply a low bound alongside an independently high local result.
    bool alias{};          ///< Reuse an archive ID on a delivery outside the information cutoff.
    bool late_cancel{};    ///< A cancellation becomes known after the original cutoff.
    bool early_bound{};    ///< Independent evidence predates its inputs.
    bool no_deadline{};    ///< Suppress an emergency deadline and its acknowledgment.
    bool unlabeled{};      ///< Strip the emergency label from an independent plan.
    bool unrelated{};      ///< Report a different object's notification against this event.
    bool wrong_role{};     ///< Provider ID disagrees with the archived secondary.
    bool change_notice{};  ///< Change a CAN flag after the evidence context was frozen.
    bool extra{};          ///< Add a record outside the declared duties.
    bool crossed{};        ///< Use an unrelated trigger for the response.
    bool undersized{};     ///< Use a volume smaller than the hard body.
    bool expired{};        ///< The selected delivery expires exactly at review.
    bool inactive{};       ///< A superseded alert expires exactly at the attempted response.
    bool clipped{};        ///< CDM knot outside the normalized horizon.
    bool off_minimum{};    ///< CDM at a different knot within the association tolerance.
    int shift{};           ///< Additional elapsed seconds, zero or one.
    int translate{};       ///< Common radial translation in meters.
    std::size_t width{1};  ///< Pair timelines per worker.
    std::string_view primary_cdm_x{};  ///< Override the primary X token and its units.
    std::string_view primary_oem_km{}; ///< Override the nominal primary X in kilometers.
    std::optional<ground::IndependentAssociation> association{}; ///< Separate state estimates.
    bool stale_revision{}; ///< Bind a prior revision of the nominal ledger.
    sequence::Mode integral{sequence::Mode::automatic}; ///< Force or prevent an integral.
    std::string_view creation{};                        ///< Override the proposal source creation.
    bool alter_header{};          ///< Modify decoded creation while retaining archived bytes.
    bool alias_roles{};           ///< Reuse a proposal without independent role evidence.
    bool retrospective{};         ///< Finish a frozen calculation after the cutoff.
    bool bad_calculation{};       ///< Report completion after assessment.
    bool future_evidence{};       ///< Supply one enclosure before its creation.
    bool later_support{};         ///< A second bound arrives one nanosecond after the cutoff.
    bool duplicate_support{};     ///< A second bound arrives exactly at the cutoff.
    bool new_secondary{};         ///< Revise only secondary B after the snapshot.
    bool retire_secondary{};      ///< Include a later cancellation of secondary B.
    manifest::Kind late_family{}; ///< Assert a future creation for this family.
    /// @brief Modify the synthetic archive before use.
    void (*amend)(manifest::Run&){};
    /// @brief The synthetic CDM models position and velocity independently.
    multistep::VelocityCheck velocity_check{multistep::VelocityCheck::diagonal};
};
/// @brief Replace a known field in the public raw CDM.
/// @param bytes Source bytes.
/// @param before Original exact token.
/// @param after Fixture token.
inline void replace(std::string& bytes, std::string_view before, std::string_view after) {
    const auto pos = bytes.find(before);
    if (pos == std::string::npos) throw std::runtime_error("Missing synthetic CDM field");
    bytes.replace(pos, before.size(), after);
}
/// @brief Generate a raw relative crossing with 15 km/s tangential velocity.
/// @param source Public CDM template.
/// @param c Fixture options.
/// @param miss Geometrical closest separation in meters.
/// @return KVN source, independently of parser and estimate.
inline std::string message(std::string source, Case c, int miss) {
    replace(source, "TCA = 2024-02-29T00:00:00",
            c.shift ? "TCA = 2024-02-29T00:00:02" : "TCA = 2024-02-29T00:00:01");
    replace(source, "137 [m]", std::to_string(miss) + " [m]");
    if (c.clipped || c.off_minimum)
        replace(source, "TCA = 2024-02-29T00:00:01", "TCA = 2024-02-29T00:00:00.990");
    replace(source, "7000000 [m]", std::to_string(7000000 + c.translate) + " [m]");
    if (!c.primary_cdm_x.empty())
        replace(source, std::to_string(7000000 + c.translate) + " [m]", c.primary_cdm_x);
    replace(source, "7000137 [m]",
            std::to_string(7000000 + c.translate + miss + int(c.wrong_state)) + " [m]");
    replace(source, "OBJECT = OBJECT1", "COMMENT HBR = 10 [m]\nOBJECT = OBJECT1");
    if (!c.emergency && miss > 100) replace(source, "1.00E-04", "1.00E-15");
    return source;
}
/// @brief Emit raw OEM knots covering the requested time about the known closest approach.
/// @param id Object index from 1 to 3.
/// @param radial Radial position in meters.
/// @param c Time, translation and grid controls.
/// @return A complete KVN product in kilometers.
inline std::string product(int id, int radial, Case c) {
    const auto label = [&](int ms) {
        return std::string("2024-02-29T00:00:0") + std::to_string(c.shift + (ms < 0 ? 0 : 1)) +
               "." + std::to_string(1000 + (ms < 0 ? 1000 : 0) + ms).substr(1);
    };
    std::ostringstream b;
    b << "CCSDS_OEM_VERS = 2.0\nCREATION_DATE = 2024-02-28T00:01:30\nORIGINATOR = CONJKIT\n"
         "META_START\nOBJECT_NAME = TEST-"
      << id << "\nOBJECT_ID = 2024-001" << char('A' + id - 1)
      << "\nCENTER_NAME = EARTH\nREF_FRAME = GCRF\nTIME_SYSTEM = UTC\nSTART_TIME = "
      << label(-c.horizon_ms) << "\nSTOP_TIME = " << label(c.horizon_ms)
      << "\nINTERPOLATION = LINEAR\nINTERPOLATION_DEGREE = 1\nMETA_STOP\n";
    const auto speed = id == 1 ? 7.5 : -7.5;
    for (int ms = -c.horizon_ms; ms <= c.horizon_ms; ms += c.refine ? 5 : 10) {
        const bool displaced = c.clipped || c.off_minimum;
        const auto x = radial + c.translate - ((displaced && id == 2 && ms >= 0) ? 5 : 0);
        b << label(ms) << ' ' << std::fixed << std::setprecision(7) << x / 1000. << ' '
          << speed * (displaced ? std::max(ms, 0) : ms) / 1000. << " 0 0 " << speed << " 0\n";
    }
    return b.str();
}
/// @brief Construct a frozen ledger through the public parser and normalizer.
/// @param c Fixture.
/// @param delta Maneuver displacement after independent propagation.
/// @param revision Primary product revision.
/// @return Ledger with exact declared interpolation and error model.
inline trajectory::Ledger ledger(Case c, int delta, std::uint64_t revision) {
    const auto t = epoch + c.shift * 1000000000LL;
    const auto parse = [&](int id, int radius) {
        auto raw = product(id, radius, c);
        if (id == 1 && delta == 0 && !c.primary_oem_km.empty())
            for (int i = 0; i < (c.refine ? 5 : 3); ++i)
                replace(raw, "7000.0000000", c.primary_oem_km);
        if (id == 1 && !c.creation.empty() &&
            (revision == 3 || (revision > 3 && c.creation <= "2024-02-29T00:00:00")))
            replace(raw, "2024-02-28T00:01:30", c.creation);
        auto parsed = io::parse_provider_oem_kvn(raw);
        if (!parsed)
            throw std::runtime_error(parsed.error().reason + " at line " +
                                     std::to_string(parsed.error().line) + "\n" + raw);
        if (id == 1 && revision == 3 && c.alter_header)
            replace(parsed->raw, "2024-02-28T00:01:30", "2024-02-28T00:01:31");
        return std::move(*parsed);
    };
    const auto a = parse(1, 7000000 + delta);
    const auto b = parse(2, 7000000 + (c.high ? 5 : 250));
    const auto d = parse(3, 6997000);
    /// @brief Frozen SHA-256 for the linear model with a one-micrometer error bound.
    constexpr digest::Hash model{0x0c, 0x62, 0x03, 0xf7, 0x17, 0xbc, 0x34, 0xf2, 0x81, 0xd7, 0xad,
                                 0xdc, 0x93, 0xfc, 0x00, 0x99, 0xad, 0xfe, 0xae, 0x92, 0x3e, 0x68,
                                 0xa2, 0x22, 0x60, 0xdb, 0x4d, 0x1f, 0x0a, 0x0a, 0xa7, 0x36};
    const schedule::ErrorBounds error{1e-6, 1e-6};
    const std::array tracks{trajectory::Source{a, 1, revision, {}, error, model},
                            trajectory::Source{b, 2, 1, {}, error, model},
                            trajectory::Source{d, 3, 1, {}, error, model}};
    return trajectory::normalize(tracks, table,
                                 {{t - (c.clipped ? 5000000 : 1000000LL * c.horizon_ms)},
                                  {t + 1000000LL * c.horizon_ms},
                                  io::Frame::gcrf,
                                  10ms,
                                  64})
        .value();
}
/// @brief Attach example archive receipts and source revisions, including measured execution.
/// @param[in,out] run Synthetic inventory. All receipts are explicitly trusted in this fixture.
/// @param request Example plan and actual archived products.
inline void freeze(manifest::Run& run, const ground::Request& request) {
    using manifest::Kind;
    using manifest::Role;
    const auto host = digest::sha256("synthetic archive");
    const auto& nominal = request.nominal.ledger;
    const auto& window = nominal.request();
    const auto& selected =
        *std::ranges::find(request.messages, request.selected, &ground::Delivery::archive);
    const auto message = io::parse_provider_cdm_kvn(selected.kvn).value();
    for (auto& x : run.inputs) {
        x.revision = manifest::Revision{1, run.cutoff, host, true};
        if (x.kind == Kind::radius)
            x.hash = ground::radius_digest(*message.hbr_m, request.nominal.volume_profile);
        if (x.kind == Kind::screening) x.hash = ground::screening_digest(request.nominal);
        if (x.kind == Kind::frames_time) x.hash = ground::offset_digest(request.table);
        if (x.kind == Kind::covariance) {
            x.received = *selected.receipt.record.received_at;
            x.revision =
                manifest::Revision{selected.receipt.record.revision,
                                   io::resolve(message.header.creation_date, request.table).value(),
                                   digest::sha256(message.header.originator), true};
        }
    }
    // Archive keys are stable across presentation order. All alternatives replace object 1.
    const auto add = [&](const trajectory::Track& t, Role role, std::uint64_t key,
                         std::uint64_t parent = 0) {
        manifest::Revision r{t.revision, t.created.value(), t.producer, true, role, parent};
        if (role == Role::dispersion) r.trial = 81;
        if (role == Role::reconstruction) {
            r.execution = 91;
            run.inputs.push_back({Kind::maneuvers, 2, t.id, run.cutoff, window.begin, window.end,
                                  digest::sha256("synthetic execution measurement 91"),
                                  manifest::Revision{91, r.created, digest::sha256("test sensor"),
                                                     true, Role::measurement}});
        }
        run.inputs.push_back(
            {Kind::ephemeris, key, t.id, run.cutoff, window.begin, window.end, t.product, r});
    };
    for (const auto& t : nominal.tracks())
        add(t, Role::nominal, t.id + 1);
    const auto& proposal =
        std::ranges::find(request.replacements, 2, &rescreen::Replacement::id)->ledger;
    for (const auto& variant : request.replacements) {
        const auto role = variant.id == 2   ? Role::candidate
                          : variant.id == 3 ? Role::dispersion
                                            : Role::reconstruction;
        add(variant.ledger.tracks().front(), role, nominal.tracks().size() + variant.id,
            (variant.id == 2 ? nominal : proposal).tracks().front().revision);
    }
}

/// @brief Reproduce a closed-form labeled encounter through the installed entry point.
/// @param bytes Public synthetic CDM template.
/// @param c Independent input and outage controls.
/// @return Owning replay or explicit execution failure.
inline std::expected<ground::Result, ground::Failure> run(const std::string& bytes, Case c = {}) {
    if (((c.inactive || c.unrelated || c.wrong_role || c.crossed) && !c.emergency) ||
        (c.inactive && !c.corrected))
        return std::unexpected(ground::Error::history);
    const auto t = epoch + c.shift * 1000000000LL;
    const auto at = [&](std::int64_t offset) { return Instant{t + offset}; };
    const auto now = at(-1000000000);
    const auto source = message(bytes, c, c.high ? 5 : 250);
    auto prior = message(bytes, c, c.high ? 250 : 5);
    if (c.unreadable) replace(prior, "7500 [m/s]", "7500 [knots]");
    const auto profile = ReportingProfile::near_earth_v17(Service::basic, Source::hac);
    const auto delivery = [&](std::uint64_t archive, std::uint32_t revision,
                              std::string_view contents, Instant received) {
        ProviderObservation observation{1, 2, 42, revision, {}, received, true, c.emergency, false};
        return ground::Delivery{
            archive,
            7,
            contents,
            {observation, ScreenEvidence{profile, Match::yes}, at(-10000000000), 37s, 37s},
            profile};
    };
    std::vector messages{delivery(71, c.corrected || c.unrelated ? 2 : 1, source, at(-2000000000))};
    if (c.corrected) messages.push_back(delivery(70, 1, prior, at(-3000000000)));
    if (c.duplicate) messages.push_back(delivery(72, c.corrected ? 2 : 1, source, at(-2000000000)));
    if (c.expired) messages.front().valid_until = at(-800000000);
    if (c.inactive) {
        messages.front().receipt.record.can_received = false;
        messages.back().valid_until = at(-2500000000);
    }
    auto other = prior;
    if (c.alias) messages.insert(messages.begin(), delivery(71, 2, source, at(-100000000)));
    if (c.unrelated || c.wrong_role) {
        replace(other, "2024-001B", "2024-001C");
        messages.front().receipt.record.can_received = false;
        messages.push_back(delivery(73, 1, other, at(-3000000000)));
        if (c.unrelated)
            messages.back().receipt.record.secondary = 3;
        else
            messages.back().receipt.record.message_id = 44;
    }
    if (c.late_cancel) {
        messages.push_back(delivery(73, 2, prior, at(-900000000)));
        messages.back().receipt.record.canceled = true;
    }
    if (c.reorder) std::ranges::reverse(messages);
    auto nominal = ledger(c, 0, c.corrected ? 2 : 1);
    const bool narrow_box = c.undersized && c.high;
    // Each supplied alternative already includes the effect of its pre-window maneuver.
    // The displacement is present from the first sample onward, with no mid-arc jump.
    const int move = narrow_box ? 12 : c.adverse ? -3000 : -1500;
    auto proposal = ledger(c, move, 3),
         dispersed = c.alias_roles ? proposal : ledger(c, move + 1, 4),
         actual = c.alias_roles ? proposal : ledger(c, move, 5);
    std::vector<rescreen::Replacement> trajectories;
    if (c.reorder) trajectories.push_back({4, actual});
    trajectories.push_back({2, proposal});
    if (!c.absent) trajectories.push_back({3, dispersed});
    if (!c.reorder) trajectories.push_back({4, actual});
    using enum rescreen::Role;
    const std::array required{
        rescreen::RequiredTrajectory{2, candidate, {}, proposal.identity()},
        rescreen::RequiredTrajectory{3, dispersion, 2, dispersed.identity()},
        rescreen::RequiredTrajectory{4, reconstruction, 2,
                                     c.reconstructed ? proposal.identity() : actual.identity()}};
    const auto population = digest::sha256("protected 1, objects 2 and 3, events 501 and 502");
    manifest::Run snapshot{now, at(1000000000), {}};
    for (unsigned k = 1; k <= unsigned(manifest::Kind::policy); ++k) {
        auto hash = digest::sha256("synthetic revision family " + std::to_string(k));
        if (k == unsigned(manifest::Kind::catalog)) hash = population;
        if (k == unsigned(manifest::Kind::ephemeris)) hash = nominal.identity();
        if (k == unsigned(manifest::Kind::ephemeris) && c.stale_revision)
            hash = ledger(c, 0, 9).identity();
        if (k == unsigned(manifest::Kind::covariance)) hash = digest::sha256(source);
        snapshot.inputs.push_back({manifest::Kind(k), 1, 0, now, at(-1000000LL * c.horizon_ms),
                                   at(1000000LL * c.horizon_ms), hash});
    }
    const screen::Sphere sphere{c.undersized ? 1. : c.sphere_m};
    std::vector<std::optional<schedule::Sweep>> volumes(nominal.edges().size() - 1,
                                                        schedule::Sweep{sphere, sphere});
    if (c.gap) volumes.front().reset();
    if (narrow_box) {
        const screen::Box box{{6., 400., 400.}};
        std::ranges::fill(volumes, schedule::Sweep{box, box});
    }
    const orbital_fleet::Plan plan{nominal,
                                   volumes,
                                   digest::sha256("sphere " + std::to_string(c.sphere_m) + " m"),
                                   {1.e-6, 40, c.limited ? 1u : 4095u},
                                   1};
    const std::array duties{ground::Duty{2, 501}, ground::Duty{3, 502}};
    ground::Request input{snapshot, plan,
                          duties,   1,
                          required, trajectories,
                          messages, 71,
                          table,    {encounter::Independent{}, {1e-4}, 1e-6, at(-500000000)},
                          c.width};
    input.policy.integral = c.integral;
    input.policy.velocity_check = c.velocity_check;
    input.policy.enclosure_provenance = digest::sha256("independent radial tail and interior cube");
    freeze(snapshot, input);
    if (c.amend) c.amend(snapshot);
    for (auto& x : snapshot.inputs) {
        if (x.kind == c.late_family) x.revision->created = at(-999999999);
        if (x.subject == 2 && c.retire_secondary)
            x.revision->retired = manifest::Retirement{at(-999999999), false};
    }
    auto latest = snapshot;
    for (auto& x : latest.inputs) {
        if (c.stale && x.kind == manifest::Kind::policy) x.hash = digest::sha256("changed policy");
        if (x.subject == 2 && c.new_secondary) ++x.revision->id;
    }
    if (narrow_box) input.policy.post_limit = .1;
    input.policy.association = c.association;
    if (c.clipped || c.off_minimum) input.policy.association_ns = 20000000;
    const auto index = ground::prepare(input);
    if (!index) return std::unexpected(index.error());
    std::vector<evidence::Record> support;
    for (auto duty : duties)
        for (unsigned scenario = 1; scenario <= 4; ++scenario) {
            if (c.missing_target && duty.secondary == 2 && scenario == 1) continue;
            if (c.missing && duty.secondary == 3 && scenario == 3) continue;
            auto scope = index->scope(duty.event, scenario);
            if (!scope) return std::unexpected(scope.error());
            // Radial sigma is 30 m. With 250 m nominal separation, overlap
            // needs a 230 m position error or 1000 m/s velocity error in 10 ms.
            // The Gaussian union bound is below 1e-11. At the 5 m crossing a
            // 2 m cube about zero lies strictly inside and has mass above 1e-4.
            Enclosure interval{0., 1.e-11};
            if (scenario == 1 && duty.secondary == 2) {
                if (c.high && !c.opposite) interval = {1.e-4, 1.};
                if (c.ambiguous) interval = {0., 2.e-4};
            }
            if (c.adverse && scenario != 1 && duty.secondary == 3) interval = {0., 1.};
            if (narrow_box && scenario != 1 && duty.secondary == 2) interval = {0., .095};
            support.push_back({*scope, now, at(1000000000),
                               digest::sha256("independent radial tail and interior cube"),
                               evidence::Source::independent, evidence::Status::applicable,
                               interval});
            support.back().created = now;
        }
    if (c.future_evidence) support.front().created = at(-999999999);
    if (c.stale_bound) input.policy.post_limit = 1.e-7;
    if (c.change_notice) messages.front().receipt.record.can_received = true;
    if (c.later_support || c.duplicate_support) {
        auto revised = support.front();
        revised.received = {now.tai_ns + (c.later_support ? 1 : 0)};
        support.insert(support.begin(), revised);
    }
    if (c.early_bound)
        for (auto& record : support)
            record.received = at(-4000000000);
    if (c.extra) {
        support.push_back(support.front());
        support.back().scope.event = 919;
    }
    std::optional<audit::Trigger> cause;
    std::vector<audit::Attempt> actions;
    if (c.emergency) {
        cause = audit::Trigger{42, c.corrected ? 2u : 1u, at(-2000000000),
                               Instant{1709078527000000000LL}, 7};
        actions.push_back({at(c.premature ? -2100000000LL : -1800000000LL), cause});
    }
    std::array labels{audit::Label{{901, 1, 2, TcaWindow::point({t})},
                                   c.emergency,
                                   c.emergency || c.high,
                                   c.emergency ? std::optional{at(-1500000000)} : std::nullopt,
                                   cause}};
    if (c.unrelated || c.inactive) {
        labels.front().trigger->received = at(-3000000000);
        labels.front().trigger->version = 1;
        labels.front().trigger->inactive_since = at(c.inactive ? -2500000000 : -2000000000);
        actions.front() = {at(-2500000000), labels.front().trigger};
    }
    if (c.wrong_role) {
        labels.front().trigger->id = 44;
        labels.front().trigger->received = at(-3000000000);
        actions.front().trigger = labels.front().trigger;
    }
    if (c.crossed) actions.front().trigger->provider = 8;
    if (c.no_deadline || c.unlabeled) {
        actions.clear();
        labels.front().deadline.reset();
    }
    if (c.unlabeled) {
        labels.front().emergency = false;
        labels.front().trigger.reset();
    }
    const std::array links{audit::Link{901, 501}};
    ground::Review review{latest,
                          now,
                          {now, population},
                          labels,
                          {0, 4000, 2000, links},
                          support,
                          actions,
                          true,
                          true,
                          true,
                          true};
    std::optional<shards::BoundedReport> verification;
    if (c.retrospective || c.retire_secondary || c.new_secondary)
        latest.cutoff = review.now = at(-999999999);
    if (c.retrospective || c.bad_calculation) review.calculated = at(-999999999);
    if (c.late_cancel || c.expired) latest.cutoff = review.now = at(-800000000);
    if (c.retry || c.damaged) {
        auto jobs = shards::Inventory::freeze(
                        plan, digest::sha256(manifest::encode(snapshot).value()), c.width)
                        .value();
        std::vector<shards::BoundedPacket> packets;
        for (std::size_t j = 1; j < jobs.size(); ++j)
            packets.push_back(jobs.execute(*jobs.task(j)).value());
        verification = jobs.join(packets);
        if (verification->reconciled() || verification->incomplete.size() != 1)
            throw std::runtime_error("Unreported omission");
        if (c.retry) {
            packets.push_back(jobs.execute(*jobs.task(0)).value());
            verification = jobs.join(packets);
        }
        review.workers = &*verification;
    }
    return ground::replay(input, review);
}
} // namespace ground_cases
