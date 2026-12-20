/**
 * @file advanced_pc.cpp
 * @brief Keep plane Pc, fixed-trial frequencies and ephemeris entry counts separate.
 * @author Watson
 */
#include "advanced_pc.hpp"
#include "json.hpp"
#include "pair_geometry.hpp"

#include <conjkit/ephemeris_pc.hpp>
#include <conjkit/orbital_sampling.hpp>
#include <conjkit/sampling.hpp>

#include <algorithm>
#include <iomanip>
#include <sstream>

namespace conjkit::case_io::pair {
namespace {
namespace ep = ephemeris_pc;
namespace orbit = orbital_sampling;
using json::flag;
using json::integer;
using json::list;
using json::number;
using json::obj;
using json::q;
using std::string_view;
using std::to_string;

/// @brief Registry name for projected disk draws.
constexpr string_view mc = "conjkit.sampling.disk";
/// @brief Registry name for the two-body contact study.
constexpr string_view orbital = "conjkit.orbital_sampling.sample";
/// @brief Registry name for the expected inward crossing count.
constexpr string_view ephemeris = "conjkit.ephemeris_pc.evaluate";
/// @brief Central confidence for fixed-size independent Bernoulli trials.
constexpr double confidence = .95;

/// @brief Test a canonical method name after expanding user aliases.
/// @param o Parsed method selection.
/// @param method Stable registry ID.
/// @return True if this method was requested.
bool requested(const Options& o, string_view method) {
    return std::ranges::find(o.analysis_methods, method) != o.analysis_methods.end();
}

/// @brief Retain the library's exact sampling error.
/// @param e Projected draw or binomial calculation error.
/// @return Stable sampling diagnostic.
string_view issue(sampling::Error e) {
    static constexpr string_view names[]{"invalid_input",   "work_limit",  "covariance",
                                         "numerical_range", "mixed_study", "incomplete"};
    static_assert(std::size(names) == unsigned(sampling::Error::incomplete) + 1);
    return names[unsigned(e)];
}

/// @brief Distinguish a failed orbit or unresolved contact from a completed miss.
/// @param e Orbital propagation, contact or aggregation error.
/// @return Stable orbital diagnostic.
string_view issue(orbit::Error e) {
    static constexpr string_view names[]{
        "invalid_input",   "unsupported_orbit", "covariance",
        "numerical_range", "no_convergence",    "unresolved_contact",
        "work_limit",      "mixed_study",       "incomplete"};
    static_assert(std::size(names) == unsigned(orbit::Error::incomplete) + 1);
    return names[unsigned(e)];
}

/// @brief Preserve the cause of a missing expected count on one segment.
/// @param s Segment without a completed integration.
/// @return Rate error when present, otherwise the ephemeris status.
string_view issue(const ep::Segment& s) {
    if (s.fault) {
        static constexpr string_view errors[]{
            "invalid_input",       "covariance",       "numerical_range", "nonpositive_curvature",
            "surface_convergence", "time_convergence", "work_limit"};
        static_assert(std::size(errors) == unsigned(rates::Error::work_limit) + 1);
        return errors[unsigned(*s.fault)];
    }
    static constexpr string_view names[]{
        "missing_both",       "missing_primary",        "missing_secondary",
        "gap_primary",        "gap_secondary",          "spacing_limit",
        "missing_covariance", "invalid_sample",         "rate_failure",
        "integrated",         "invalid_interpolant",    "unsupported_interpolation",
        "unsupported_frame",  "unresolved_interpolant", "inconsistent_transport"};
    static_assert(std::size(names) == unsigned(ep::Status::inconsistent_transport) + 1);
    return names[unsigned(s.status)];
}

/// @brief Report unavailable evidence without assigning a numerical value.
/// @param[in,out] row Method data, initially with a null estimate.
/// @param why Computational or input failure.
/// @param[out] finished Cleared on failure.
/// @param[out] out Human report.
/// @return Updated JSON record.
std::string unavailable(json::Object& row, string_view why, bool& finished, std::ostream& out) {
    finished = false;
    row["reason"] = q(why);
    out << " unavailable (" << why << ")\n";
    return obj(row);
}

/// @brief Integrate inward flux on the ledger's original stencils, without a passage assumption.
/// @param ledger Normalized trajectory and covariance support.
/// @param radius Combined hard-body radius in meters.
/// @param[in,out] finished Cleared if any segment or join lacks support.
/// @param[out] out Human report.
/// @return Window count and coverage diagnostics as JSON.
std::string entries(const trajectory::Ledger& ledger, double radius, bool& finished,
                    std::ostream& out) {
    const ep::Options options{.max_spacing = ledger.request().max_spacing,
                              .max_intervals = ledger.request().max_intervals,
                              .integration = {.max_step_s = .25}};
    json::Object row{{"method", q(ephemeris)},
                     {"quantity", q("expected_inward_entries")},
                     {"expected_entries", "null"},
                     {"reason", "null"},
                     {"max_step_s", number(options.integration.max_step_s)}};
    out << "Ephemeris expected inward entries over the window";
    const auto report = ep::evaluate(ledger, radius, encounter::Independent{}, options);
    if (!report) {
        static constexpr string_view errors[]{
            "invalid_pair", "invalid_frame",   "invalid_track",  "invalid_options",
            "invalid_utc",  "invalid_product", "interval_limit", "numerical_range"};
        static_assert(std::size(errors) == unsigned(ep::Error::numerical_range) + 1);
        return unavailable(row, errors[unsigned(report.error())], finished, out);
    }
    row["intervals"] = to_string(report->segments.size());
    row["unavailable"] = to_string(report->unavailable);
    row["evaluations"] = to_string(report->quality.evaluations);
    row["angular_delta_per_s"] = number(report->quality.angular_delta);
    row["underflow"] = flag(report->quality.underflow);
    row["converged"] = flag(report->quality.converged);
    json::List gaps;
    string_view why = "incompatible_transition";
    double delta{};
    for (const auto& s : report->segments) {
        if (s.history) {
            delta = std::max(delta, s.history->refinement_delta);
        } else {
            if (gaps.empty()) why = issue(s);
            gaps.push_back(obj({{"begin_ns", integer(s.begin.tai_ns)},
                                {"end_ns", integer(s.end.tai_ns)},
                                {"reason", q(issue(s))}}));
        }
    }
    row["gaps"] = list(gaps);
    row["max_time_delta"] = gaps.size() == report->segments.size() ? "null" : number(delta);
    if (!report->total) return unavailable(row, why, finished, out);
    row["expected_entries"] = number(report->total->nc);
    out << " = " << report->total->nc << " (count only, " << report->quality.evaluations
        << " evaluations";
    if (report->quality.underflow) out << ", remote flux underflow";
    out << ")\n";
    return obj(row);
}

/// @brief Draw independent full Cartesian states and test continuous two-body contact.
/// @param o Fixed trial controls.
/// @param inputs Common grid and simultaneous measured distribution, if supplied.
/// @param radius Combined hard-body radius in meters.
/// @param[in,out] row Stores the propagation inputs and any failed trial index.
/// @return Verified trial counts or a failure that invalidates the entire sample.
std::expected<sampling::Counts, string_view> orbital_trials(const Options& o, const Inputs& inputs,
                                                            double radius, json::Object& row) {
    const auto grid = inputs.ledger.edges();
    // A single distribution cannot reproduce discontinuities or fill missing state coverage.
    for (const auto& track : inputs.ledger.tracks()) {
        for (const auto& arc : track.arcs) {
            if (arc.status != trajectory::Status::available)
                return std::unexpected(pair_screen::detail::status_reason(arc.status));
            if (arc.profile != trajectory::Profile::cubic)
                return std::unexpected("linear_interpolation");
        }
        for (const auto& t : track.transitions)
            if (t.epoch > grid.front() && t.epoch < grid.back() &&
                (t.kind != trajectory::BoundaryKind::smooth || !t.compatible()))
                return std::unexpected("trajectory_transition");
    }
    const auto& anchor = inputs.anchor;
    if (!anchor) return std::unexpected(anchor.error());
    const auto epoch = anchor->epoch;
    const orbit::Window window{ep::Orbital{}.mu_m3_s2,
                               pair_screen::detail::delta_ns(epoch, grid.front()) * 1.e-9,
                               pair_screen::detail::delta_ns(epoch, grid.back()) * 1.e-9,
                               radius,
                               0.,
                               4096};
    row["epoch_ns"] = integer(epoch.tai_ns);
    row["mu_m3_s2"] = number(window.mu_m3_s2);
    row["begin_s"] = number(window.begin_s);
    row["end_s"] = number(window.end_s);
    row["max_intervals"] = to_string(window.max_intervals);
    orbit::Matrix joint{};
    const auto& states = anchor->states;
    for (unsigned n = 0; n < 2; ++n) {
        const auto& covariance = anchor->covariances[n];
        for (unsigned j = 0; j < 6; ++j)
            std::ranges::copy(covariance[j], joint[6 * n + j].begin() + 6 * n);
        if (const auto test = orbit::propagate(states[n], window.mu_m3_s2, 0.); !test)
            return std::unexpected(issue(test.error()));
    }
    const auto factor = orbit::cholesky(joint);
    if (!factor) return std::unexpected("requires_positive_definite_full_covariance");
    const orbit::Study plan{states, *factor, window, o.seed, o.trials, confidence};
    const auto shard = orbit::sample(plan, 0, o.trials);
    if (!shard) {
        const auto& error = shard.error();
        if (error.trial) row["failed_trial"] = to_string(*error.trial);
        return std::unexpected(std::visit([](auto e) { return issue(e); }, error.cause));
    }
    const auto result = orbit::aggregate(plan, std::array{*shard});
    if (!result)
        return std::unexpected(std::visit([](auto e) { return issue(e); }, result.error().cause));
    return result->counts;
}

/// @brief Sample exactly the same plane and hard-body radius as the deterministic methods.
/// @param o Fixed trial controls.
/// @param visit Prepared plane or a retained projection issue.
/// @param radius Combined hard-body radius in meters.
/// @return Verified disk counts or a failure.
std::expected<sampling::Counts, string_view>
plane_trials(const Options& o, const pair_screen::Visit& visit, double radius) {
    if (!visit.plane) return std::unexpected(visit.plane_reason);
    const sampling::Study plan{*visit.plane, radius, o.seed, o.trials};
    const auto shard = sampling::disk(plan, 0, o.trials);
    if (!shard) return std::unexpected(issue(shard.error()));
    const auto counts = sampling::aggregate(plan, std::array{*shard});
    if (!counts) return std::unexpected(issue(counts.error()));
    return *counts;
}

/// @brief Report fixed-size frequencies with central and one-sided Clopper-Pearson limits.
/// @param o Fixed trial controls.
/// @param inputs Trajectory support and measured orbital distribution.
/// @param radius Combined hard-body radius in meters.
/// @param visit Null selects continuous orbital contact over the whole time window.
/// @param[in,out] finished Cleared on a sampling or confidence calculation failure.
/// @param[out] out Human report.
/// @return JSON sampling record.
std::string sample(const Options& o, const Inputs& inputs, double radius,
                   const pair_screen::Visit* visit, bool& finished, std::ostream& out) {
    json::Object row{{"method", q(visit ? mc : orbital)},
                     {"quantity", q(visit ? "plane_hit_fraction" : "window_contact_fraction")},
                     {"trials", to_string(o.trials)},
                     {"seed", integer(o.seed)},
                     {"hits", "null"},
                     {"fraction", "null"},
                     {"interval", "null"},
                     {"reason", "null"},
                     {"confidence", number(confidence)}};
    out << (visit ? "Projected Monte Carlo" : "Two-body orbital Monte Carlo over the window");
    const auto counts =
        visit ? plane_trials(o, *visit, radius) : orbital_trials(o, inputs, radius, row);
    if (!counts) return unavailable(row, counts.error(), finished, out);
    row["hits"] = to_string(counts->hits);
    const auto result = sampling::fixed(*counts, confidence);
    if (!result) return unavailable(row, issue(result.error()), finished, out);
    const auto& bounds = result->central;
    row["fraction"] = number(result->fraction);
    row["interval"] = list({number(bounds.lower), number(bounds.upper)});
    row["one_sided_upper"] = number(result->marginal.upper);
    out << " = " << result->fraction << " (" << counts->hits << '/' << counts->trials
        << " hits, seed " << o.seed << ")  95% interval [" << bounds.lower << ", " << bounds.upper
        << "]";
    if (!counts->hits) out << "  zero hits leave positive risk";
    out << '\n';
    return obj(row);
}

/// @brief Retain numerical diagnostics for the original visit estimates in the same order.
/// @param o Automatic or explicit method selection.
/// @param visit Single projected encounter, including failed estimates.
/// @param[in,out] finished Cleared on an unavailable required estimate.
/// @param[out] out Human report.
/// @return Method diagnostics, with an adopted estimate in automatic mode only.
json::Object compare(const Options& o, const pair_screen::Visit& visit, bool& finished,
                     std::ostream& out) {
    const bool automatic = o.selection == "auto";
    const pair_screen::Estimate* selected{};
    json::List diagnostics;
    double low = 1., high = 0.;
    unsigned successful{};
    for (const auto& e : visit.estimates) {
        json::Object row{{"method", q(method_id(e.method))},
                         {"reason", e.pc ? "null" : q(e.reason)}};
        if (e.pc) {
            if (!selected) selected = &e;
            ++successful;
            low = std::min(low, e.pc->value);
            high = std::max(high, e.pc->value);
            row["evaluations"] = to_string(e.evaluations);
            row["refinement_delta"] = number(e.refinement_delta);
            row["adaptive_fallback"] = flag(e.adaptive_fallback);
            if (o.explain) {
                out << "  " << method_id(e.method) << "  ";
                if (e.evaluations)
                    out << e.evaluations << " evaluations, final change " << e.refinement_delta;
                else
                    out << "closed form";
                if (e.adaptive_fallback) out << ", adaptive fallback";
                out << '\n';
            }
        } else if (!automatic)
            finished = false;
        diagnostics.push_back(obj(row));
    }
    json::Object comparison{{"diagnostics", list(diagnostics)}};
    if (successful > 1) {
        comparison["absolute_spread"] = number(high - low);
        if (o.explain) out << "  Local quadrature spread " << high - low << '\n';
    }
    if (automatic) {
        comparison["selected"] = selected ? q(method_id(selected->method)) : "null";
        comparison["pc"] = selected ? number(selected->pc->value) : "null";
        if (selected) {
            comparison["reason"] = "null";
            out << "  Auto selected " << method_id(selected->method)
                << " for local Pc = " << selected->pc->value << '\n';
        } else {
            const auto why =
                visit.plane ? string_view{"no_successful_quadrature"} : visit.plane_reason;
            comparison["reason"] = q(why);
            out << "  No eligible local estimate (" << why << ")\n";
            finished = false;
        }
    }
    return comparison;
}
} // namespace

void select_methods(Options& o) {
    string_view names = o.selection;
    if (names == "auto")
        names = "disk,elrod,foster,principal_circle";
    else if (names == "all")
        names = "foster,elrod,disk,principal_circle,mc,orbital,ephemeris";
    while (true) {
        const auto end = names.find(',');
        const auto token = names.substr(0, end);
        string_view id;
        if (token == "mc" || token == "monte_carlo" || token == mc)
            id = mc;
        else if (token == "orbital" || token == "orbital_mc" || token == orbital)
            id = orbital;
        else if (token == "ephemeris" || token == ephemeris)
            id = ephemeris;
        else {
            const auto method = parse_method(token);
            o.request.methods.push_back(method);
            id = method_id(method);
        }
        if (requested(o, id)) json::fail(2, "duplicate probability method");
        o.analysis_methods.push_back(id);
        if (end == names.npos) break;
        names.remove_prefix(end + 1);
    }
    o.request.prepare_plane = requested(o, mc);
    o.orbital = requested(o, orbital);
    if (o.sampling_controls && !o.request.prepare_plane && !requested(o, orbital))
        json::fail(2, "--trials and --seed require mc, orbital or all");
    if (!o.explain && o.selection != "auto" &&
        o.analysis_methods.size() == o.request.methods.size())
        o.selection.clear();
}

std::string advanced(const Options& o, const Inputs& inputs, const pair_screen::Result& result,
                     bool& finished, std::string& text) {
    if (!result.combined || !o.request.independent)
        json::fail(2, "probability methods require two radii and independent Gaussian errors");
    const auto radius = result.combined->meters;
    const bool local = !o.request.methods.empty() || requested(o, mc);
    json::List names, assumptions, visits;
    std::ostringstream out;
    out << std::setprecision(10);
    for (auto id : o.analysis_methods)
        names.push_back(q(id));
    json::Object data{{"selection", q(o.selection)}, {"methods", list(names)}};
    const auto explain = [&](string_view statement) {
        assumptions.push_back(q(statement));
        if (o.explain) out << statement << '\n';
    };
    if (o.selection == "auto") {
        constexpr string_view policy =
            "Auto takes the first successful local integral in order of disk, Elrod, Foster and "
            "principal circle. Disk uses adaptive quadrature and a closed form when available.";
        data["policy"] = q(policy);
        out << policy << '\n';
        explain("Monte Carlo adds sampling noise on this plane. Orbital sampling changes the "
                "motion model. Ephemeris integration counts inward entries.");
    }
    if (local)
        explain("Local Pc needs an interior minimum and adequate relative speed. The relative "
                "motion and covariance assumptions need separate review for each pass. "
                "Multiple local probabilities cannot simply be summed.");
    if (requested(o, orbital))
        explain("Two-body trials need simultaneous inertial states and positive-definite 6x6 "
                "covariances. They propagate Earth-centered ellipses from one epoch, ignoring "
                "later trajectory samples, maneuvers and perturbations.");
    if (requested(o, orbital) || requested(o, mc))
        explain("The central 95% Clopper-Pearson interval covers fixed-size sampling uncertainty "
                "under the model. A shared seed can correlate results across visits.");
    if (requested(o, ephemeris))
        explain("Every inward crossing contributes to the expected count. Initial occupancy "
                "is excluded and repeated entries can raise the count above one.");
    if (local && result.visits.empty()) {
        finished = false;
        data["reason"] = q(result.complete && result.decision == pair_screen::Decision::outside
                               ? "no_screening_visit"
                               : "incomplete_screen");
    }
    if (local) {
        for (const auto& visit : result.visits) {
            std::ostringstream summary;
            summary << std::setprecision(10);
            auto row = compare(o, visit, finished, summary);
            row["visit"] = to_string(visits.size() + 1);
            if (requested(o, mc))
                row["monte_carlo"] = sample(o, inputs, radius, &visit, finished, summary);
            if (!summary.view().empty())
                out << "Visit " << visits.size() + 1 << '\n' << summary.view();
            visits.push_back(obj(row));
        }
        data["local"] = list(visits);
    }
    if (requested(o, orbital)) data["orbital"] = sample(o, inputs, radius, nullptr, finished, out);
    if (requested(o, ephemeris)) data["ephemeris"] = entries(inputs.ledger, radius, finished, out);
    data["assumptions"] = list(assumptions);
    text = out.str();
    return obj(data);
}
} // namespace conjkit::case_io::pair
