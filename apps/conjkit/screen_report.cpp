/**
 * @file screen_report.cpp
 * @brief Preserve pair screening coverage, timing brackets and probability evidence in reports.
 * @author Watson
 */
#include "screen.hpp"
#include "viewer.hpp"
#include <algorithm>
#include <iostream>
#include <sstream>
#include <iomanip>

namespace conjkit::case_io::pair {
namespace ps = pair_screen;
using json::flag;
using json::integer;
using json::number;
using json::obj;
using json::q;

/// @brief Keep the geometric decision independent of the completeness flag.
/// @param value Any-time decision over the common interval.
/// @return Stable result name.
std::string_view decision(ps::Decision value) {
    if (value == ps::Decision::inside) return "conjunction";
    if (value == ps::Decision::outside) return "no_conjunction";
    return "indeterminate";
}

/// @brief Name a nominal physical contact test independently of the screening threshold.
/// @param result Pair result.
/// @return Contact status for two spherical objects.
std::string_view contact(const ps::Result& result) {
    if (!result.contact) return "unknown_radii";
    if (*result.contact == ps::Decision::inside) return "contact";
    if (*result.contact == ps::Decision::outside) return "separated";
    return "indeterminate";
}

/// @brief Format exact source times for human review.
/// @param t Time on the original common scale.
/// @param relative Whether timestamps count seconds from a shared origin.
/// @return Absolute UTC or TAI, or shared elapsed seconds.
std::string timestamp(Instant t, bool relative) {
    if (!relative) return utc_label(t).value_or(std::to_string(t.tai_ns) + " ns TAI");
    auto digits = std::to_string(t.tai_ns);
    const auto count = digits.size() - (t.tai_ns < 0);
    if (count < 10) digits.insert(t.tai_ns < 0, 10 - count, '0');
    digits.insert(digits.size() - 9, ".");
    return digits + " s";
}

namespace {
/// @brief Serialize a missing quantity as an explicit JSON null.
/// @param value Finite value if available.
/// @return JSON scalar.
std::string scalar(std::optional<double> value) {
    return value ? number(*value) : "null";
}

/// @brief Serialize an optional, ordered set of three components.
/// @param v XYZ or RTN components.
/// @return JSON array or null.
std::string vector_json(const std::optional<Vec3>& v) {
    if (!v) return "null";
    return json::list({number((*v)[0]), number((*v)[1]), number((*v)[2])});
}

/// @brief Preserve integer nanoseconds across language boundaries.
/// @param time Outer bounds on an event.
/// @return Two exact nanosecond strings or null.
std::string interval(const std::optional<TcaWindow>& time) {
    if (!time) return "null";
    return json::list({integer(time->earliest().tai_ns), integer(time->latest().tai_ns)});
}

} // namespace

std::string_view advice(std::string_view why) {
    if (why.contains("covariance"))
        return "Check for valid bracketing covariance on both objects in the state frame. Use "
               "--primary-covariance and --secondary-covariance for separate series.";
    if (why.contains("dependence") || why.contains("independent"))
        return "Use --independent only when independent Gaussian errors are justified.";
    if (why.contains("radius") || why.contains("radii"))
        return "Provide physical radii in meters and a screen covering their sum.";
    if (why.contains("spacing") || why.contains("gap"))
        return "Check the original sample spacing with inspect. Supply denser samples or justify a "
               "larger --max-gap-s.";
    if (why.contains("frame"))
        return "Supply matching inertial axes. --frame declares CSV axes and never rotates data.";
    if (why.contains("slow"))
        return "Relative motion may curve across the encounter. Review the speed and use a "
               "supported orbital model.";
    if (why.contains("linear"))
        return "Include Cartesian velocities at each state for a local Pc estimate.";
    if (why.contains("overlap") || why.contains("boundary") || why.contains("window"))
        return "Extend the ephemerides across the requested interval and check the time origin.";
    if (why.contains("unavailable input"))
        return "Verify the file exists and is readable. YAML paths are relative to their document.";
    if (why.contains("output")) return "Use a new directory under an existing writable parent.";
    return "Inspect the input epochs and coverage, then check the numerical and model limits in "
           "the trajectory guide.";
}

/// @brief Summarize assumptions and collect each distinct remedy once.
/// @param o Selected statistical model and explanation flag.
/// @param inputs Requested and actual temporal support.
/// @param r Pair geometry and probability diagnostics.
/// @return Applicable model notes and distinct checks for unresolved evidence.
std::vector<std::string_view> explanations(const Options& o, const Inputs& inputs,
                                           const ps::Result& r) {
    std::vector<std::string_view> notes;
    if (!o.explain) return notes;
    notes.push_back(
        "The screen tests nominal center distance. Physical contact uses the sum of both radii.");
    if (o.request.independent &&
        (o.request.method || !o.request.methods.empty() || o.request.prepare_plane))
        notes.push_back("Local 2D Pc assumes independent Gaussian errors, nearly straight relative "
                        "motion and nearly constant covariance at closest approach.");
    const auto add = [&](std::string_view reason) {
        if (reason.empty() || reason == "not_requested") return;
        const auto hint = advice(reason);
        if (std::ranges::find(notes, hint) == notes.end()) notes.push_back(hint);
    };
    if (!inputs.full) add("window");
    for (const auto& gap : r.gaps)
        add(gap.reason);
    for (const auto& v : r.visits) {
        add(v.pc_reason);
        if (o.request.prepare_plane) add(v.plane_reason);
        add(v.tca_reason);
        for (const auto& e : v.estimates)
            add(e.reason);
    }
    return notes;
}

/// @brief Write a complete machine-readable pair result.
/// @param o Parsed settings.
/// @param inputs Both normalized tracks.
/// @param r Results over the overlap.
/// @param complete Whether all required work succeeded.
/// @param analysis Additional method evidence as JSON or an empty string.
/// @return Pair result with a final newline.
/// @param catalog Skip plotting samples for catalog members with no visits.
std::string serialize(const Options& o, const Inputs& inputs, const ps::Result& r, bool complete,
                      const std::string& analysis, bool catalog) {
    json::List objects, visits, gaps;
    const auto& req = o.request;
    const auto& ledger = inputs.ledger;
    const auto grid = ledger.edges();
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& source = o.objects[i];
        const auto& track = ledger.tracks()[i];
        const auto n = std::ranges::count(track.arcs, trajectory::Status::available,
                                          &trajectory::Arc::covariance_status);
        objects.push_back(obj({{"id", q(source.id)},
                               {"source_id", q(track.object_id)},
                               {"radius_m", scalar(source.radius_m)},
                               {"covariance_intervals", std::to_string(n)},
                               {"provenance_sha256", q(digest::hex(track.provenance))}}));
    }
    for (const auto& v : r.visits) {
        json::Object row{
            {"confirmed", flag(v.confirmed)},
            {"begin_ns", integer(v.begin.tai_ns)},
            {"end_ns", integer(v.end.tai_ns)},
            {"entry_ns", interval(v.entry)},
            {"exit_ns", interval(v.exit)},
            {"tca_ns", interval(v.tca)},
            {"tca_estimate_ns", v.tca_offset_ns ? integer(display_time(v).tai_ns) : "null"},
            {"tca_offset_ns", scalar(v.tca_offset_ns)},
            {"tca_reason", v.tca_reason.empty() ? "null" : q(v.tca_reason)},
            {"miss_m", scalar(v.miss_m)},
            {"surface_clearance_m", scalar(v.clearance_m)},
            {"relative_velocity_mps", vector_json(v.velocity_mps)},
            {"relative_speed_mps", scalar(v.speed_mps)},
            {"rtn_m", vector_json(v.rtn_m)}};
        if (!o.pc_command) {
            row["pc"] = v.pc ? number(v.pc->value) : "null";
            row["pc_reason"] = v.pc ? "null" : q(v.pc_reason);
        } else {
            json::List estimates;
            for (const auto& e : v.estimates)
                estimates.push_back(obj({{"method", q(method_id(e.method))},
                                         {"pc", e.pc ? number(e.pc->value) : "null"},
                                         {"reason", e.pc ? "null" : q(e.reason)}}));
            row["estimates"] = json::list(estimates);
        }
        if (v.plane) {
            const auto& p = *v.plane;
            row["plane"] = obj({{"mean_m", json::list({number(p.mean_m[0]), number(p.mean_m[1])})},
                                {"xx_m2", number(p.xx_m2)},
                                {"xy_m2", number(p.xy_m2)},
                                {"yy_m2", number(p.yy_m2)}});
        }
        if (!inputs.relative && v.tca) {
            const auto first = utc_label(v.tca->earliest()), last = utc_label(v.tca->latest());
            if (first && last) row["tca_utc"] = json::list({q(*first), q(*last)});
            if (v.tca_offset_ns) {
                if (const auto time = utc_label(display_time(v)))
                    row["tca_estimate_utc"] = q(*time);
            }
        }
        visits.push_back(obj(row));
    }
    for (const auto& g : r.gaps)
        gaps.push_back(obj({{"begin_ns", integer(g.begin.tai_ns)},
                            {"end_ns", integer(g.end.tai_ns)},
                            {"reason", q(g.reason)}}));
    const auto& c = r.coverage;
    json::Object data{
        {"schema", q(!o.pc_command ? "conjkit.screen/v1" : "conjkit.pc/v1")},
        {"version", q(CONJKIT_VERSION)},
        {"objects", json::list(objects)},
        {"ledger_sha256", q(digest::hex(ledger.identity()))},
        {"frame", q(ledger.request().frame == ReferenceFrame::gcrf ? "GCRF" : "EME2000")},
        {"time_basis", q(inputs.relative ? "elapsed" : "TAI_1970")},
        {"begin_ns", integer(grid.front().tai_ns)},
        {"end_ns", integer(grid.back().tai_ns)},
        {"screen_radius_m", number(req.sphere.radius_m)},
        {"max_gap_ns", integer(o.max_gap.count())},
        {"combined_radius_m", r.combined ? number(r.combined->meters) : "null"},
        {"decision", q(decision(r.decision))},
        {"nominal_contact", q(contact(r))},
        {"complete", flag(complete)},
        {"screen_complete", flag(r.complete)},
        {"coverage", obj({{"intervals", std::to_string(c.total)},
                          {"outside", std::to_string(c.outside)},
                          {"hits", std::to_string(c.hits)},
                          {"missing", std::to_string(c.missing)},
                          {"faults", std::to_string(c.faults)},
                          {"unresolved", std::to_string(c.unresolved)}})},
        {"compute_pc", q(o.require_pc ? "required"
                         : req.method ? "when_available"
                                      : "never")},
        {"dependence", req.independent ? q("independent") : "null"},
        {"min_speed_mps", number(req.minimum_speed_mps)},
        {"time_tolerance_s", number(req.refinement.tolerance_s)},
        {"visits", json::list(visits)},
        {"gaps", json::list(gaps)}};
    if (!o.pc_command) {
        data["pc_method"] = req.method ? q(method_id(*req.method)) : "null";
    } else {
        json::List names;
        for (auto method : req.methods)
            names.push_back(q(method_id(method)));
        data["methods"] = json::list(names);
        if (r.visits.empty() && (!req.methods.empty() || req.prepare_plane))
            data["pc_reason"] =
                q(r.complete && r.decision == ps::Decision::outside ? "no_screening_visit"
                                                                    : "incomplete_screen");
    }
    data["full_coverage"] = flag(inputs.full && r.complete);
    if (!inputs.relative) {
        const auto put_utc = [&](const char* key, Instant t) {
            if (auto label = utc_label(t)) data[key] = q(*label);
        };
        put_utc("begin_utc", grid.front());
        put_utc("end_utc", grid.back());
        if (inputs.requested_start) put_utc("requested_start_utc", *inputs.requested_start);
        if (inputs.requested_stop) put_utc("requested_stop_utc", *inputs.requested_stop);
    }
    data["require_full_coverage"] = flag(o.window.require_full);
    if (inputs.requested_start)
        data["requested_start_ns"] = integer(inputs.requested_start->tai_ns);
    if (inputs.requested_stop) data["requested_stop_ns"] = integer(inputs.requested_stop->tai_ns);
    if (!analysis.empty()) data["analysis"] = analysis;
    if (o.explain) {
        json::List notes;
        for (auto line : explanations(o, inputs, r))
            notes.push_back(q(line));
        data["explanations"] = json::list(notes);
    }
    if (!catalog || !r.visits.empty()) data["trace"] = trace(inputs, r);
    return obj(data) + "\n";
}

namespace {
/// @brief One row per visit and requested method, with blanks for unavailable evidence.
/// @param o Requested method.
/// @param inputs Time basis.
/// @param r All retained visits.
/// @param analysis Supplemental method evidence, including the projected sampling rows.
/// @return CSV including a header even if no visits were retained.
std::string csv(const Options& o, const Inputs& inputs, const ps::Result& r,
                const std::string& analysis) {
    const bool sampled = o.request.prepare_plane;
    const auto extra = sampled ? json::parse(analysis) : json::Document{};
    std::ostringstream out;
    out << "visit,time_basis,confirmed,begin_ns,end_ns,entry_lo_ns,entry_hi_ns,exit_lo_ns,exit_hi_"
           "ns,"
           "tca_lo_ns,tca_hi_ns,tca_estimate_ns,tca_offset_ns,tca_reason,miss_m,surface_clearance_"
           "m,vx_mps,vy_mps,vz_mps,"
           "speed_mps,radial_m,transverse_m,normal_m,pc_method,pc,pc_reason";
    if (sampled) out << ",hits,trials,seed,confidence,lower,upper";
    out << '\n';
    const auto bounds = [&](const auto& w) {
        if (w)
            out << w->earliest().tai_ns << ',' << w->latest().tai_ns;
        else
            out << ',';
    };
    const auto value = [&](const auto& x) {
        if (x) out << number(*x);
    };
    const auto vec = [&](const auto& v) {
        for (unsigned j = 0; j < 3; ++j) {
            out << ',';
            if (v) out << number((*v)[j]);
        }
    };
    unsigned index{};
    const auto geometry = [&](const ps::Visit& v) {
        out << index << ',' << (inputs.relative ? "elapsed" : "TAI_1970") << ','
            << flag(v.confirmed) << ',' << v.begin.tai_ns << ',' << v.end.tai_ns << ',';
        bounds(v.entry);
        out << ',';
        bounds(v.exit);
        out << ',';
        bounds(v.tca);
        out << ',';
        if (v.tca_offset_ns) out << display_time(v).tai_ns;
        out << ',';
        value(v.tca_offset_ns);
        out << ',' << v.tca_reason << ',';
        value(v.miss_m);
        out << ',';
        value(v.clearance_m);
        vec(v.velocity_mps);
        out << ',';
        value(v.speed_mps);
        vec(v.rtn_m);
        out << ',';
    };
    const auto write = [&](const ps::Visit& v, std::optional<ps::Method> method,
                           const std::optional<CollisionProbability>& pc, std::string_view why) {
        geometry(v);
        if (method) out << method_id(*method);
        out << ',';
        if (pc) out << number(pc->value);
        out << ',' << why << (sampled ? ",,,,,," : "") << '\n';
    };
    for (const auto& v : r.visits) {
        ++index;
        if (v.estimates.empty() && !sampled) write(v, o.request.method, v.pc, v.pc_reason);
        for (const auto& e : v.estimates)
            write(v, e.method, e.pc, e.reason);
        if (sampled) {
            geometry(v);
            const auto& mc = extra["local"][index - 1]["monte_carlo"];
            out << json::str(mc, "method");
            for (auto name : {"fraction", "reason", "hits", "trials", "seed", "confidence"}) {
                out << ',';
                if (mc[name].IsString())
                    out << json::str(mc, name);
                else if (mc[name].IsNumber())
                    out << json::dump(mc[name]);
            }
            if (mc["interval"].IsArray())
                out << ',' << json::dump(mc["interval"][0]) << ',' << json::dump(mc["interval"][1]);
            else
                out << ",,";
            out << '\n';
        }
    }
    return out.str();
}

/// @brief Print physical units and avoid implying a unique event time for a bracket.
/// @param o Input labels and selected method.
/// @param inputs Common time origin.
/// @param r Screening result.
/// @param complete All required work succeeded.
void print(const Options& o, const Inputs& inputs, const ps::Result& r, bool complete) {
    auto& out = std::cout;
    const auto time = [&](Instant t) { return timestamp(t, inputs.relative); };
    const auto grid = inputs.ledger.edges();
    out << std::setprecision(10) << o.objects[0].id << " / " << o.objects[1].id << "   "
        << decision(r.decision) << "   " << (complete ? "complete" : "incomplete") << '\n'
        << "Overlap [" << time(grid.front()) << ", " << time(grid.back()) << "]\n"
        << "Screen " << o.request.sphere.radius_m << " m";
    if (!inputs.full) out << "   requested window clipped";
    if (r.combined) out << "   HBR " << r.combined->meters << " m   nominal " << contact(r);
    if (inputs.requested_start || inputs.requested_stop)
        out << "\nRequested ["
            << (inputs.requested_start ? time(*inputs.requested_start) : "earliest") << ", "
            << (inputs.requested_stop ? time(*inputs.requested_stop) : "latest") << "]";
    out << "\nIntervals " << r.coverage.total << "   missing " << r.coverage.missing
        << "   unresolved " << r.coverage.unresolved << "   faults " << r.coverage.faults << '\n';
    for (const auto& g : r.gaps)
        out << "  " << g.reason << " [" << time(g.begin) << ", " << time(g.end) << "]\n";
    if ((!o.request.methods.empty() || o.request.prepare_plane) && r.visits.empty())
        out << "No screening visit available for a local Pc comparison.\n";
    unsigned i{};
    for (const auto& v : r.visits) {
        out << "\nVisit " << ++i << (v.confirmed ? " confirmed" : " possible") << " ["
            << time(v.begin) << ", " << time(v.end) << "]\n";
        const auto bracket = [&](std::string_view name, const auto& w) {
            out << "  " << name << " ";
            if (w)
                out << "[" << time(w->earliest()) << ", " << time(w->latest()) << "]";
            else
                out << (name == "TCA" ? v.tca_reason : "not bracketed");
            out << '\n';
        };
        bracket("Entry", v.entry);
        bracket("TCA", v.tca);
        bracket("Exit", v.exit);
        if (v.tca_offset_ns)
            out << "  Estimated TCA " << time(display_time(v)) << '\n';
        else if (v.tca)
            out << "  Estimate unavailable (" << v.tca_reason << ")\n";
        if (v.miss_m) out << "  Estimated miss " << *v.miss_m << " m";
        if (v.clearance_m) out << "   surface clearance " << *v.clearance_m << " m";
        if (v.speed_mps) out << "   relative speed " << *v.speed_mps << " m/s";
        if (v.miss_m || v.speed_mps) out << '\n';
        if (v.rtn_m) out << "  RTN " << vector_json(v.rtn_m) << " m\n";
        if (v.velocity_mps)
            out << "  Relative velocity " << vector_json(v.velocity_mps) << " m/s\n";
        const auto estimate = [&](ps::Method method, const std::optional<CollisionProbability>& pc,
                                  std::string_view why) {
            out << "  Pc (" << method_id(method) << ") ";
            if (pc)
                out << pc->value;
            else
                out << "unavailable (" << why << ")";
            out << '\n';
        };
        if (o.request.method) estimate(*o.request.method, v.pc, v.pc_reason);
        for (const auto& e : v.estimates)
            estimate(e.method, e.pc, e.reason);
    }
}
} // namespace

void report(const Options& options, const Inputs& inputs, const pair_screen::Result& result,
            bool complete, const std::string& analysis) {
    const auto data = (options.output || options.json)
                          ? serialize(options, inputs, result, complete, analysis)
                          : std::string{};
    if (options.output) {
        publish_report(*options.output,
                       {{!options.pc_command ? "screen.json" : "pc.json", data},
                        {"encounters.csv", csv(options, inputs, result, analysis)},
                        {"range.svg", plot(options, inputs, result)}},
                       data, options.html);
    }
    if (options.json)
        std::cout << data;
    else {
        print(options, inputs, result, complete);
        for (auto note : explanations(options, inputs, result))
            std::cout << note << '\n';
        if (options.output) std::cout << "\nResults in " << options.output->string() << '\n';
    }
}
} // namespace conjkit::case_io::pair
