/**
 * @file compare.cpp
 * @brief Classify changes in encounters over a common window and summarize each catalog member.
 * @author Watson
 */
#include "screening/compare.hpp"
#include "screening/catalog.hpp"
#include "screening/options.hpp"
#include "screening/report.hpp"
#include "screening/screen.hpp"
#include "inputs/trajectory.hpp"
#include "json.hpp"
#include <array>
#include <filesystem>
#include <iomanip>
#include <sstream>
#include <utility>

namespace conjkit::case_io::pair::comparison {
namespace {
namespace fs = std::filesystem;
namespace ps = pair_screen;
using json::fail;
using json::q;

/// @brief Retain the grid only for the current catalog member.
struct Screen {
    Inputs inputs;     ///< Clipped pair ledger on its original time scale.
    ps::Result result; ///< All visits and unresolved intervals.
    bool finished;     ///< Completeness under the selected probability policy.

    /// @brief Apply the same pair evaluator and completion rules as the screen command.
    /// @param o Settings for this scenario.
    /// @param primary Selected primary trajectory.
    /// @param secondary Current catalog member.
    /// @param other Alternate primary for aligning both scenarios on a common interval.
    Screen(const Options& o, const Product& primary, const Product& secondary, const Product* other)
        : inputs(normalize_pair(primary, secondary, o.max_gap, other, o.window)),
          result(evaluate(o, inputs)), finished(complete(o, result)) {}
};

/// @brief Compare any-visit decisions only over a fully classified common time window.
/// @param a Nominal screen.
/// @param b Proposed screen.
/// @return Stable change label or an indeterminate result for incomplete coverage.
std::string_view change(const Screen& a, const Screen& b) {
    if (!a.result.complete || !b.result.complete ||
        a.result.decision == ps::Decision::indeterminate ||
        b.result.decision == ps::Decision::indeterminate)
        return "indeterminate";
    if (a.result.decision == ps::Decision::inside)
        return b.result.decision == ps::Decision::inside ? "inside_both" : "removed";
    return b.result.decision == ps::Decision::inside ? "introduced" : "outside_both";
}

/// @brief Enclose a file name or object ID in a single quoted CSV field.
/// @param text Original text including any literal quotes.
/// @return Quoted field with embedded quotes doubled.
std::string field(std::string_view text) {
    std::string out = "\"";
    for (char c : text) {
        if (c == '"') out += c;
        out += c;
    }
    return out + '"';
}

/// @brief Fields present for each version of the primary trajectory.
constexpr std::array columns{
    "decision", "contact",     "confirmed_visits", "miss_count", "min_resolved_miss_m",
    "pc_count", "max_local_pc"};

/// @brief Append one scenario, retaining missing probabilities as blanks.
/// @param[out] csv Destination row after its shared fields.
/// @param screen Member results for one path.
void summarize(std::ostream& csv, const Screen& screen) {
    const auto& r = screen.result;
    std::optional<double> miss, pc;
    std::size_t confirmed{}, resolved{}, computed{};
    for (const auto& v : r.visits) {
        if (v.confirmed) ++confirmed;
        if (v.miss_m) {
            ++resolved;
            if (!miss || *v.miss_m < *miss) miss = v.miss_m;
        }
        if (v.pc) {
            ++computed;
            if (!pc || v.pc->value > *pc) pc = v.pc->value;
        }
    }
    csv << ',' << decision(r.decision) << ',' << contact(r) << ',' << confirmed << ',' << resolved
        << ',';
    if (miss) csv << json::number(*miss);
    csv << ',' << computed << ',';
    if (pc) csv << json::number(*pc);
}

/// @brief Report each visit separately. Separate visits may have different peak risk and miss.
/// @param[out] out Human-readable catalog summary.
/// @param screen Geometry and optional probability results.
/// @param requested Whether a missing Pc should be reported.
/// @param explain Whether to include explanations.
void describe(std::ostream& out, const Screen& screen, bool requested, bool explain) {
    const auto& r = screen.result;
    out << decision(r.decision);
    if (!screen.finished) out << " (incomplete)";
    if (!screen.inputs.full) out << " (requested window clipped)";
    if (r.contact) out << "  physical spheres " << contact(r);
    for (const auto& v : r.visits) {
        out << "\n    " << (v.confirmed ? "confirmed" : "possible");
        if (v.tca_offset_ns)
            out << "  " << timestamp(display_time(v), screen.inputs.relative);
        else
            out << "  " << v.tca_reason;
        if (v.miss_m) out << "  miss " << *v.miss_m << " m";
        if (v.clearance_m) out << "  clearance " << *v.clearance_m << " m";
        if (v.pc)
            out << "  Pc " << v.pc->value;
        else if (requested)
            out << "  Pc unavailable (" << v.pc_reason << ')';
        if (explain && requested && !v.pc) out << "  " << advice(v.pc_reason);
        if (explain && !v.tca_reason.empty()) out << "  " << advice(v.tca_reason);
    }
    for (const auto& g : r.gaps) {
        out << "\n    " << g.reason << " [" << timestamp(g.begin, screen.inputs.relative) << ", "
            << timestamp(g.end, screen.inputs.relative) << "]";
        if (explain) out << "  " << advice(g.reason);
    }
    if (explain && !screen.inputs.full) out << "\n    " << advice("window");
    out << '\n';
}

/// @brief Accumulate visit counts and extrema for catalog sorting and review.
/// @param[in,out] entry Member statistics across all included paths.
/// @param s Screen to include in the member statistics.
/// @param requested Whether to count missing local probability estimates.
void observe(Entry& entry, const Screen& s, bool requested) {
    entry.clipped |= !s.inputs.full;
    for (const auto& v : s.result.visits) {
        entry.confirmed += v.confirmed;
        entry.unresolved += !v.confirmed || !v.tca_offset_ns || !v.miss_m;
        entry.missing += requested && !v.pc;
        if (v.pc && (!entry.pc || v.pc->value > *entry.pc)) entry.pc = v.pc->value;
        if (v.miss_m && (!entry.miss || *v.miss_m < *entry.miss)) entry.miss = v.miss_m;
        if (v.tca_offset_ns && (!entry.tca || display_time(v) < *entry.tca))
            entry.tca = display_time(v);
    }
}
} // namespace

IdentityDecision require_same_primary(const Product& nominal, const Product& proposed) {
    auto decision = compare_identity(nominal.identity, proposed.identity);
    if (decision.match == IdentityMatch::different)
        fail(2, "nominal and proposed spacecraft differ by " + std::string(decision.basis) + " (" +
                    nominal.id + " and " + proposed.id + ")");
    if (decision.match == IdentityMatch::indeterminate) {
        if (nominal.identity.format != ProductFormat::csv &&
            proposed.identity.format != ProductFormat::csv)
            fail(2, "cannot verify the same spacecraft for " + nominal.id + " and " + proposed.id +
                        ". Supply a common catalog or international designator.");
        decision.basis = "caller_assumed";
    }
    return decision;
}

std::string headings(bool compare) {
    std::string line = "file,id,complete,change,time_basis,begin_ns,end_ns";
    for (const auto* role : {"nominal", "proposed"}) {
        for (auto column : columns)
            line += "," + std::string(role) + "_" + column;
        if (!compare) break;
    }
    line += ",full_coverage,error";
    if (compare) line += ",identity_match,identity_basis";
    return line + "\n";
}

void analyze(Entry& entry, Options o, Object file, const Product& a, const Product* proposed,
             const Catalog& catalog) {
    if (fs::equivalent(o.objects[0].ephemeris, file.ephemeris) ||
        (proposed && fs::equivalent(catalog.proposed->ephemeris, file.ephemeris)))
        fail(2, "catalog contains a primary trajectory " + file.ephemeris.string());
    const auto b = read_product(file, file.ephemeris.stem().string());
    if (catalog.radii) {
        if (!catalog.radii->contains(b.id)) fail(2, "missing radius for " + b.id);
        file.radius_m = catalog.radii->at(b.id);
    }
    entry.file = file.ephemeris.filename().string();
    entry.id = b.id;
    entry.keys = b.identity.keys();
    o.objects[1] = std::move(file);
    bind_radii(o);
    std::ostringstream csv, text;
    text << std::setprecision(10) << entry.file << " (" << entry.id << ")  ";
    csv << field(entry.file) << ',' << field(entry.id);
    json::Object row{{"file", q(entry.file)}, {"id", q(entry.id)}};
    const bool details = o.json || o.output;
    try {
        const Screen nominal(o, a, b, proposed);
        auto replacement = o;
        std::optional<Screen> alternative;
        if (proposed) {
            replacement.objects[0] = *catalog.proposed;
            alternative.emplace(replacement, *proposed, b, &a);
            entry.delta = change(nominal, *alternative);
            row["change"] = q(entry.delta);
        }
        entry.finished = nominal.finished && (!alternative || alternative->finished);
        const auto grid = nominal.inputs.ledger.edges();
        const bool relative = nominal.inputs.relative;
        csv << ',' << json::flag(entry.finished) << ',' << entry.delta << ','
            << (relative ? "elapsed" : "TAI_1970") << ',' << grid.front().tai_ns << ','
            << grid.back().tai_ns;
        text << "[" << timestamp(grid.front(), relative) << ", " << timestamp(grid.back(), relative)
             << "]  ";
        if (proposed) text << entry.delta << "\n  nominal   ";
        const auto record = [&](const char* name, const Screen& s, const Options& settings) {
            observe(entry, s, o.request.method.has_value());
            if (details) row[name] = serialize(settings, s.inputs, s.result, s.finished, {}, true);
            if (o.output) summarize(csv, s);
            if (!o.json) describe(text, s, o.request.method.has_value(), o.explain);
        };
        record("nominal", nominal, o);
        if (alternative) {
            text << "  proposed  ";
            record("proposed", *alternative, replacement);
        }
        const bool covered = !entry.clipped && nominal.result.complete &&
                             (!alternative || alternative->result.complete);
        csv << ',' << json::flag(covered) << ',';
        row["full_coverage"] = json::flag(covered);
    } catch (const Diagnostic& e) {
        if (e.code != 4) fail(e.code, entry.file + " " + e.message);
        row["error"] = q(e.message);
        row["nominal"] = "null";
        row["full_coverage"] = "false";
        if (proposed) {
            entry.delta = "indeterminate";
            row["change"] = q(entry.delta);
            row["proposed"] = "null";
        }
        csv << ",false," << entry.delta << ",,,"
            << std::string(columns.size() * (proposed ? 2 : 1), ',') << ",false,"
            << field(e.message);
        text << "indeterminate (" << e.message << ")\n";
        if (o.explain) text << "    " << advice(e.message) << '\n';
        if (o.explain) row["advice"] = q(advice(e.message));
    }
    row["complete"] = json::flag(entry.finished);
    if (details) entry.data = json::obj(row);
    if (o.output) entry.csv = csv.str();
    if (!o.json) entry.text = text.str();
}
} // namespace conjkit::case_io::pair::comparison
