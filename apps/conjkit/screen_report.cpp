/**
 * @file screen_report.cpp
 * @brief Preserve pair screening coverage, timing brackets and probability evidence in reports.
 * @author Watson
 */
#include "screen.hpp"
#include "publication.hpp"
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

/// @brief Write a complete machine-readable pair result.
/// @param o Parsed settings.
/// @param inputs Both normalized tracks.
/// @param r Results over the overlap.
/// @param complete Whether all required work succeeded.
/// @return Pair result with a final newline.
std::string serialize(const Options& o, const Inputs& inputs, const ps::Result& r, bool complete) {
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
        if (req.methods.empty()) {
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
        {"schema", q(req.methods.empty() ? "conjkit.screen/v1" : "conjkit.pc/v1")},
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
    if (req.methods.empty()) {
        data["pc_method"] = req.method ? q(method_id(*req.method)) : "null";
    } else {
        json::List names;
        for (auto method : req.methods)
            names.push_back(q(method_id(method)));
        data["methods"] = json::list(names);
        if (r.visits.empty())
            data["pc_reason"] =
                q(r.complete && r.decision == ps::Decision::outside ? "no_screening_visit"
                                                                    : "incomplete_screen");
    }
    return obj(data) + "\n";
}

namespace {
/// @brief One row per visit and requested method, with blanks for unavailable evidence.
/// @param o Requested method.
/// @param inputs Time basis.
/// @param r All retained visits.
/// @return CSV including a header even if no visits were retained.
std::string csv(const Options& o, const Inputs& inputs, const ps::Result& r) {
    std::ostringstream out;
    out << "visit,time_basis,confirmed,begin_ns,end_ns,entry_lo_ns,entry_hi_ns,exit_lo_ns,exit_hi_"
           "ns,"
           "tca_lo_ns,tca_hi_ns,tca_estimate_ns,tca_offset_ns,tca_reason,miss_m,surface_clearance_"
           "m,vx_mps,vy_mps,vz_mps,"
           "speed_mps,radial_m,transverse_m,normal_m,pc_method,pc,pc_reason\n";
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
    const auto write = [&](const ps::Visit& v, std::optional<ps::Method> method,
                           const std::optional<CollisionProbability>& pc, std::string_view why) {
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
        if (method) out << method_id(*method);
        out << ',';
        if (pc) out << number(pc->value);
        out << ',' << why << '\n';
    };
    for (const auto& v : r.visits) {
        ++index;
        if (v.estimates.empty()) write(v, o.request.method, v.pc, v.pc_reason);
        for (const auto& e : v.estimates)
            write(v, e.method, e.pc, e.reason);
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
    if (r.combined) out << "   HBR " << r.combined->meters << " m   nominal " << contact(r);
    out << "\nIntervals " << r.coverage.total << "   missing " << r.coverage.missing
        << "   unresolved " << r.coverage.unresolved << "   faults " << r.coverage.faults << '\n';
    for (const auto& g : r.gaps)
        out << "  " << g.reason << " [" << time(g.begin) << ", " << time(g.end) << "]\n";
    if (!o.request.methods.empty() && r.visits.empty())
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
            bool complete) {
    const auto data = serialize(options, inputs, result, complete);
    if (options.output) {
        Publication(*options.output)
            .commit({{options.request.methods.empty() ? "screen.json" : "pc.json", data},
                     {"encounters.csv", csv(options, inputs, result)},
                     {"range.svg", plot(options, inputs, result)}});
    }
    if (options.json)
        std::cout << data;
    else {
        print(options, inputs, result, complete);
        if (options.output) std::cout << "\nResults in " << options.output->string() << '\n';
    }
}
} // namespace conjkit::case_io::pair
