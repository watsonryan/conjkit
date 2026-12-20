/**
 * @file catalog.cpp
 * @brief Screen a directory of trajectories against one primary or two versions of it.
 * @author Watson
 */
#include "screen_input.hpp"
#include "publication.hpp"
#include <algorithm>
#include <cctype>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>

namespace conjkit::case_io::pair {
namespace {
namespace fs = std::filesystem;
namespace ps = pair_screen;
using json::fail;
using json::q;

/// @brief Find trajectory files and match separate covariance by exact file stem.
/// @param directory Nonrecursive input directory.
/// @param defaults Frame and optional common radius for the secondary objects.
/// @param[out] ignored Names outside the supported file types.
/// @return Members in deterministic filename order.
std::vector<Object> members(const fs::path& directory, const Object& defaults,
                            std::vector<std::string>& ignored) {
    std::error_code ec;
    if (!fs::is_directory(directory, ec)) fail(3, "unavailable catalog " + directory.string());
    std::vector<Object> files;
    std::map<std::string, fs::path> covariance;
    std::set<std::string> stems;
    for (const auto& entry : fs::directory_iterator(directory)) {
        const auto& path = entry.path();
        auto ext = path.extension().string();
        for (auto& c : ext)
            c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        if (ext != ".oem" && ext != ".kvn" && ext != ".xml" && ext != ".csv") {
            ignored.push_back(path.filename().string());
            continue;
        }
        if (!entry.is_regular_file()) fail(3, "expected regular file " + path.string());
        const auto stem = path.stem().string();
        if (ext == ".csv" && stem.ends_with("_cov")) {
            if (!covariance.emplace(stem.substr(0, stem.size() - 4), path).second)
                fail(2, "duplicate covariance file for " + stem);
        } else {
            if (!stems.insert(stem).second) fail(2, "ambiguous catalog stem " + stem);
            files.push_back(defaults);
            files.back().ephemeris = path;
        }
    }
    if (files.empty()) fail(2, "no CSV, OEM, XML or KVN trajectories in " + directory.string());
    std::ranges::sort(files, {}, &Object::ephemeris);
    std::ranges::sort(ignored);
    for (auto& file : files) {
        if (auto node = covariance.extract(file.ephemeris.stem().string()); node)
            file.covariance = node.mapped();
    }
    if (!covariance.empty()) fail(2, "unmatched covariance " + covariance.begin()->second.string());
    return files;
}

/// @brief Retain the grid only for the current catalog member.
struct Screen {
    Inputs inputs;     ///< Clipped pair ledger on its original time scale.
    ps::Result result; ///< All visits and unresolved intervals.
    bool finished;     ///< Completeness under the selected probability policy.

    /// @brief Apply the same pair evaluator and completion rules as the screen command.
    Screen(const Options& o, const Product& primary, const Product& secondary, const Product* other)
        : inputs(normalize_pair(primary, secondary, o.max_gap, other)), result(evaluate(o, inputs)),
          finished(complete(o, result)) {}
};

/// @brief Compare any-visit decisions only over a fully classified common time window.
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
void describe(std::ostream& out, const Screen& screen, bool requested) {
    const auto& r = screen.result;
    out << decision(r.decision);
    if (!screen.finished) out << " (incomplete)";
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
    }
    for (const auto& g : r.gaps)
        out << "\n    " << g.reason << " [" << timestamp(g.begin, screen.inputs.relative) << ", "
            << timestamp(g.end, screen.inputs.relative) << "]";
    out << '\n';
}

/// @brief Accumulate summaries in input order, retaining full pair JSON only on request.
struct Report {
    json::List rows;         ///< One record per catalog member, including unavailable pairs.
    std::ostringstream csv;  ///< One row per secondary across both scenarios.
    std::ostringstream text; ///< Human-readable decisions and individual visits.
    bool finished{true};     ///< False if any screen lacks required evidence.

    /// @brief Label statistics with their trajectory and units.
    explicit Report(bool compare) {
        text << std::setprecision(10);
        csv << "file,id,complete,change,time_basis,begin_ns,end_ns";
        const auto headings = [&](const std::string& version) {
            for (auto name : columns)
                csv << ',' << version << '_' << name;
        };
        headings("nominal");
        if (compare) headings("proposed");
        csv << ",error\n";
    }

    /// @brief Record all known geometry and return an explicit row for a disjoint window.
    void append(const Options& o, const Product& a, const Product& b, const Options& replacement,
                const Product* proposed) {
        const auto file = o.objects[1].ephemeris.filename().string();
        json::Object row{{"file", q(file)}, {"id", q(b.id)}};
        const bool details = o.json || o.output;
        csv << field(file) << ',' << field(b.id);
        text << file << " (" << b.id << ")  ";
        try {
            const Screen nominal(o, a, b, proposed);
            std::optional<Screen> alternative;
            if (proposed) alternative.emplace(replacement, *proposed, b, &a);
            const auto ok = nominal.finished && (!alternative || alternative->finished);
            finished &= ok;
            const auto delta = alternative ? change(nominal, *alternative) : std::string_view{};
            row["complete"] = json::flag(ok);
            if (details)
                row["nominal"] = serialize(o, nominal.inputs, nominal.result, nominal.finished);
            const auto grid = nominal.inputs.ledger.edges();
            const bool relative = nominal.inputs.relative;
            csv << ',' << json::flag(ok) << ',' << delta << ','
                << (relative ? "elapsed" : "TAI_1970") << ',' << grid.front().tai_ns << ','
                << grid.back().tai_ns;
            text << "[" << timestamp(grid.front(), relative) << ", "
                 << timestamp(grid.back(), relative) << "]  ";
            summarize(csv, nominal);
            if (alternative) {
                row["change"] = q(delta);
                if (details)
                    row["proposed"] = serialize(replacement, alternative->inputs,
                                                alternative->result, alternative->finished);
                summarize(csv, *alternative);
                text << delta << "\n  nominal   ";
            }
            csv << ",\n";
            describe(text, nominal, o.request.method.has_value());
            if (alternative) {
                text << "  proposed  ";
                describe(text, *alternative, o.request.method.has_value());
            }
        } catch (const Diagnostic& e) {
            if (e.code != 4) fail(e.code, file + " " + e.message);
            finished = false;
            row["complete"] = "false";
            row["error"] = q(e.message);
            row["nominal"] = "null";
            if (proposed) {
                row["change"] = q("indeterminate");
                row["proposed"] = "null";
            }
            csv << ",false," << (proposed ? "indeterminate" : "") << ",,,"
                << std::string(columns.size() * (proposed ? 2 : 1), ',') << ',' << field(e.message)
                << '\n';
            text << "indeterminate (" << e.message << ")\n";
        }
        if (details) rows.push_back(json::obj(row));
    }
};
} // namespace

int run_catalog(Options o, Catalog catalog) {
    auto& primary = o.objects[0];
    const auto a = read_product(primary, primary.ephemeris.stem().string());
    std::optional<Product> proposed;
    if (catalog.proposed) {
        auto& path = *catalog.proposed;
        // Only an explicit --frame can change the GCRF default of a CSV proposal.
        path.frame = o.objects[1].frame;
        path.radius_m = primary.radius_m;
        proposed = read_product(path, primary.id);
        if (a.oem && proposed->oem && proposed->id != a.id)
            fail(2, "nominal and proposed OEMs must identify the same primary");
    }
    std::vector<std::string> ignored;
    auto files = members(catalog.directory, o.objects[1], ignored);
    std::set<std::string> seen;
    Report report(proposed.has_value());
    for (auto& file : files) {
        if (fs::equivalent(primary.ephemeris, file.ephemeris) ||
            (proposed && fs::equivalent(catalog.proposed->ephemeris, file.ephemeris)))
            fail(2, "catalog contains a primary trajectory " + file.ephemeris.string());
        const auto b = read_product(file, file.ephemeris.stem().string());
        if (!seen.insert(b.id).second) fail(2, "duplicate catalog object " + b.id);
        if (catalog.radii) {
            if (!catalog.radii->contains(b.id)) fail(2, "missing radius for " + b.id);
            file.radius_m = catalog.radii->at(b.id);
        }
        o.objects[1] = std::move(file);
        bind_radii(o);
        auto replacement = o;
        if (proposed) replacement.objects[0] = *catalog.proposed;
        report.append(o, a, b, replacement, proposed ? &*proposed : nullptr);
    }

    const auto radius = json::number(o.request.sphere.radius_m);
    const auto count = std::to_string(files.size());
    if (o.json || o.output) {
        json::List excluded;
        for (const auto& name : ignored)
            excluded.push_back(q(name));
        json::Object data{{"schema", q(proposed ? "conjkit.compare-trajectories/v1"
                                                : "conjkit.catalog-screen/v1")},
                          {"primary", q(primary.id)},
                          {"nominal_file", q(primary.ephemeris.filename().string())},
                          {"screen_radius_m", radius},
                          {"complete", json::flag(report.finished)},
                          {"members", count},
                          {"ignored", json::list(excluded)},
                          {"results", json::list(report.rows)}};
        if (proposed) data["proposed_file"] = q(catalog.proposed->ephemeris.filename().string());
        const auto encoded = json::obj(data) + "\n";
        if (o.output)
            Publication(*o.output).commit({{proposed ? "comparison.json" : "catalog.json", encoded},
                                           {"summary.csv", report.csv.str()}});
        if (o.json) std::cout << encoded;
    }
    if (!o.json) {
        std::cout << primary.id << " against " << count
                  << (files.size() == 1 ? " object" : " objects") << "   screen " << radius
                  << " m   " << (report.finished ? "complete" : "incomplete") << '\n';
        for (const auto& name : ignored)
            std::cout << "Ignored " << name << '\n';
        if (o.request.method && o.request.independent)
            std::cout << "Local Pc method " << method_id(*o.request.method) << '\n';
        std::cout << report.text.str();
        if (o.output) std::cout << "Results in " << o.output->string() << '\n';
    }
    return report.finished ? 0 : 4;
}
} // namespace conjkit::case_io::pair
