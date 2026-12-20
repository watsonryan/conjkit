/**
 * @file advanced_pc.cpp
 * @brief Keep plane Pc, fixed-trial frequencies and ephemeris entry counts separate.
 * @author Watson
 */
#include "advanced_pc.hpp"
#include "json.hpp"
#include "covariance_json.hpp"
#include "pair_geometry.hpp"

#include <conjkit/ephemeris_pc.hpp>
#include <conjkit/sampling.hpp>

#include <algorithm>
#include <iomanip>
#include <sstream>

namespace conjkit::case_io::pair {
namespace {
namespace ep = ephemeris_pc;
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
    static constexpr string_view names[]{"missing_both",
                                         "missing_primary",
                                         "missing_secondary",
                                         "gap_primary",
                                         "gap_secondary",
                                         "spacing_limit",
                                         "missing_covariance",
                                         "invalid_sample",
                                         "rate_failure",
                                         "integrated",
                                         "invalid_interpolant",
                                         "unsupported_interpolation",
                                         "unsupported_frame",
                                         "unresolved_interpolant",
                                         "inconsistent_transport",
                                         "missing_velocity_covariance",
                                         "unexpected_velocity_covariance"};
    static_assert(std::size(names) == unsigned(ep::Status::unexpected_velocity_covariance) + 1);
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
/// @param request Requested ephemeris model and covariance handling.
/// @param[in,out] finished Cleared if any segment or join lacks support.
/// @param[out] out Human report.
/// @return Window count and coverage diagnostics as JSON.
std::string entries(const trajectory::Ledger& ledger, double radius, const Options& request,
                    bool& finished, std::ostream& out) {
    const bool orbital = request.ephemeris_model == "cara";
    const bool reduced = request.ephemeris_model == "position-only";
    ep::Options options{.max_spacing = ledger.request().max_spacing,
                        .max_intervals = ledger.request().max_intervals,
                        .integration = {.max_step_s = .25},
                        .transport =
                            reduced ? ep::Transport::position_only : ep::Transport::sampled};
    if (orbital) options.orbital = ep::Orbital{.conditioning = request.request.covariance_policy};
    json::Object row{{"method", q(ephemeris)},
                     {"quantity", q("expected_inward_entries")},
                     {"covariance_model", q(orbital   ? "cara_orbital"
                                            : reduced ? "position_only"
                                                      : "full_state")},
                     {"expected_entries", "null"},
                     {"reason", "null"},
                     {"max_step_s", number(options.integration.max_step_s)}};
    out << "Ephemeris expected inward entries over the window"
        << (orbital   ? " (CARA orbital covariance transport)"
            : reduced ? " (position-only transport)"
                      : " (full-state transport)");
    const auto report = ep::evaluate(ledger, radius, encounter::Independent{}, options);
    if (!report) {
        static constexpr string_view errors[]{
            "invalid_pair", "invalid_frame",   "invalid_track",  "invalid_options",
            "invalid_utc",  "invalid_product", "interval_limit", "numerical_range"};
        static_assert(std::size(errors) == unsigned(ep::Error::numerical_range) + 1);
        return unavailable(row, errors[unsigned(report.error())], finished, out);
    }
    if (orbital) {
        row["covariance"] = orbital_json(*report);
        row["omitted_intervals"] = to_string(report->omitted.size());
        if (report->remediation.clipped)
            out << ", " << report->remediation.clipped << " eigenvalue adjustments at "
                << report->remediation.floor_m2 << " m²";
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
    std::array<bool, 2> mismatch{}, missing{};
    for (const auto& s : report->segments) {
        if (s.history) {
            delta = std::max(delta, s.history->refinement_delta);
        } else {
            if (gaps.empty()) why = issue(s);
            json::Object affected;
            for (unsigned i = 0; i < 2; ++i) {
                const auto role = i ? "secondary" : "primary";
                if (s.geometry_status[i] != trajectory::Status::available) {
                    affected[role] = q(pair_screen::detail::status_reason(s.geometry_status[i]));
                } else if (s.covariance_status[i] != trajectory::Status::available) {
                    missing[i] |= s.covariance_status[i] == trajectory::Status::missing_covariance;
                    affected[role] = q(pair_screen::detail::status_reason(s.covariance_status[i]));
                } else if (s.covariance_mismatch[i]) {
                    mismatch[i] = true;
                    affected[role] = q(reduced ? "unexpected_velocity_covariance"
                                               : "missing_velocity_covariance");
                }
            }
            gaps.push_back(obj({{"begin_ns", integer(s.begin.tai_ns)},
                                {"end_ns", integer(s.end.tai_ns)},
                                {"objects", obj(affected)},
                                {"reason", q(issue(s))}}));
        }
    }
    row["gaps"] = list(gaps);
    row["max_time_delta"] = gaps.size() == report->segments.size() ? "null" : number(delta);
    if (!report->total) {
        std::string detail;
        const auto describe = [&](const std::array<bool, 2>& targets, string_view action) {
            if (!targets[0] && !targets[1]) return;
            if (!detail.empty()) detail += ' ';
            detail += targets[0] && targets[1] ? "Both objects"
                      : targets[0]             ? "Primary"
                                               : "Secondary";
            detail += action;
        };
        describe(missing, " lacked bracketing covariance on at least one interval.");
        describe(mismatch,
                 reduced
                     ? " supplied a full state covariance. Position-only transport requires 3x3 "
                       "inputs on both paths."
                     : " supplied a position covariance alone. Full-state transport needs velocity "
                       "covariance and position-velocity cross-covariance on both paths.");
        if (!detail.empty()) row["detail"] = q(detail);
        const auto encoded = unavailable(row, why, finished, out);
        if (!detail.empty()) out << detail << '\n';
        return encoded;
    }
    row["expected_entries"] = number(report->total->nc);
    out << " = " << report->total->nc << " (count only, " << report->quality.evaluations
        << " evaluations";
    if (report->quality.underflow) out << ", remote flux underflow";
    out << ")\n";
    return obj(row);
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
/// @param radius Combined hard-body radius in meters.
/// @param visit Prepared encounter plane or projection failure for one screening visit.
/// @param[in,out] finished Cleared on a sampling or confidence calculation failure.
/// @param[out] out Human report.
/// @return JSON sampling record.
std::string sample(const Options& o, double radius, const pair_screen::Visit& visit, bool& finished,
                   std::ostream& out) {
    json::Object row{{"method", q(mc)},
                     {"quantity", q("plane_hit_fraction")},
                     {"trials", to_string(o.trials)},
                     {"seed", integer(o.seed)},
                     {"hits", "null"},
                     {"fraction", "null"},
                     {"interval", "null"},
                     {"reason", "null"},
                     {"confidence", number(confidence)}};
    out << "Projected Monte Carlo";
    const auto counts = plane_trials(o, visit, radius);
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
            row["covariance"] = covariance_json(e.covariance);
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
        names = "foster,elrod,disk,principal_circle,mc,ephemeris";
    while (true) {
        const auto end = names.find(',');
        const auto token = names.substr(0, end);
        string_view id;
        if (token == "mc" || token == "monte_carlo" || token == mc)
            id = mc;
        else if (token == "two_body" || token == "orbital" || token == "orbital_mc" ||
                 token == "conjkit.orbital_sampling.sample")
            json::fail(2, "Two-body propagation ignores later trajectory samples. Use "
                          "--method trajectory_mc --factors modes.yaml for path errors or "
                          "--method ensemble with paired realizations.");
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
    if (!o.ephemeris_model.empty() && !requested(o, ephemeris))
        json::fail(2, "--ephemeris-model requires ephemeris or all");
    o.request.prepare_plane = requested(o, mc);
    if (o.sampling_controls && !o.request.prepare_plane)
        json::fail(2, "--trials and --seed require mc, trajectory_mc or all");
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
        explain("Monte Carlo adds sampling noise on this plane. Ephemeris integration counts "
                "inward entries.");
    }
    if (local)
        explain("Local Pc needs an interior minimum and adequate relative speed. The relative "
                "motion and covariance assumptions need separate review for each pass. "
                "Multiple local probabilities cannot simply be summed.");
    if (requested(o, mc))
        explain("The central 95% Clopper-Pearson interval covers fixed-size sampling uncertainty "
                "under the model. A shared seed can correlate results across visits.");
    const bool reduced = o.ephemeris_model == "position-only";
    if (requested(o, ephemeris)) {
        explain("Every inward crossing contributes to the expected count. Initial occupancy "
                "is excluded and repeated entries can raise the count above one.");
        if (o.ephemeris_model == "cara")
            explain("Five-knot interpolation follows the supplied state history. Two-body "
                    "state transitions transport the supplied 6x6 covariances between epochs.");
        else
            explain(reduced
                        ? "Position-only transport uses linear relative position covariance and "
                          "half its derivative for the velocity-position block. It assumes zero "
                          "conditional dispersion of relative velocity given relative position."
                        : "Full-state transport requires a 6x6 covariance at each bracketing epoch "
                          "on both paths.");
    }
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
            if (requested(o, mc)) row["monte_carlo"] = sample(o, radius, visit, finished, summary);
            if (!summary.view().empty())
                out << "Visit " << visits.size() + 1 << '\n' << summary.view();
            visits.push_back(obj(row));
        }
        data["local"] = list(visits);
    }
    if (requested(o, ephemeris))
        data["ephemeris"] = entries(inputs.ledger, radius, o, finished, out);
    data["assumptions"] = list(assumptions);
    text = out.str();
    return obj(data);
}
} // namespace conjkit::case_io::pair
