/**
 * @file catalog.cpp
 * @brief Screen a directory of trajectories against one primary or two versions of it.
 * @author Watson
 */
#include "screen_input.hpp"
#include "viewer.hpp"
#include <atomic>
#include <future>
#include <mutex>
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
        if (ext != ".oem" && ext != ".ocm" && ext != ".kvn" && ext != ".xml" && ext != ".csv") {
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
    /// @param o Settings for this scenario.
    /// @param primary Selected primary trajectory.
    /// @param secondary Current catalog member.
    /// @param other Alternate primary for aligning both scenarios on a common interval.
    Screen(const Options& o, const Product& primary, const Product& secondary, const Product* other)
        : inputs(normalize_pair(primary, secondary, o.max_gap, other, o.window)),
          result(evaluate(o, inputs)),
          finished(complete(o, result) && (!o.window.require_full || inputs.full)) {}
};

/// @brief Compare any-visit decisions only over a fully classified common time window.
/// @param a Nominal screen.
/// @param b Proposed screen.
/// @return Stable change label or an indeterminate result for incomplete coverage.
/// @param strict Require support for the complete requested interval.
std::string_view change(const Screen& a, const Screen& b, bool strict) {
    if ((strict && (!a.inputs.full || !b.inputs.full)) || !a.result.complete ||
        !b.result.complete || a.result.decision == ps::Decision::indeterminate ||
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

/// @brief Retain one catalog member after releasing its interpolation and screening workspace.
struct Entry {
    IdentityKeys keys;        ///< Provider evidence retained for duplicate detection.
    std::string id,           ///< Object identifier.
        file,                 ///< Original file name.
        data,                 ///< Serialized JSON member.
        csv,                  ///< Summary row.
        text;                 ///< Console summary.
    std::string_view delta{}; ///< Any-visit change on a common window.
    /// @brief Whether the required member classifications succeeded.
    bool finished{}, clipped{}; ///< Required work and clipping status.
    /// @brief Total confirmed visits across both versions of the primary.
    std::size_t confirmed{}, missing{}; ///< Visits and unavailable requested estimates.
    std::size_t unresolved{}; ///< Possible visits or visits without resolved minimum geometry.
    /// @brief Highest available local probability across the evaluated paths.
    std::optional<double> pc, miss; ///< Maximum computed Pc and minimum resolved separation.
    std::optional<Instant> tca;     ///< First estimated closest approach.
    std::exception_ptr error;       ///< Worker fault, raised in filename order.

    /// @brief Rank the member using extrema across the included paths.
    /// @param s Screen to include in the member statistics.
    /// @param requested Whether to count missing local probability estimates.
    void observe(const Screen& s, bool requested) {
        clipped |= !s.inputs.full;
        for (const auto& v : s.result.visits) {
            confirmed += v.confirmed;
            unresolved += !v.confirmed || !v.tca_offset_ns || !v.miss_m;
            missing += requested && !v.pc;
            if (v.pc && (!pc || v.pc->value > *pc)) pc = v.pc->value;
            if (v.miss_m && (!miss || *v.miss_m < *miss)) miss = v.miss_m;
            if (v.tca_offset_ns && (!tca || display_time(v) < *tca)) tca = display_time(v);
        }
    }
    /// @brief Preserve mandatory review items when the operator limits routine output.
    /// @return True if this row must remain visible regardless of rank.
    bool attention() const { return !finished || clipped || missing || unresolved; }
    /// @brief Order gaps, introduced encounters and missing probability before routine rows.
    /// @return Ascending review order with incomplete coverage first.
    int priority() const {
        if (!finished || clipped || unresolved) return 0;
        if (delta == "introduced") return 1;
        if (missing) return 2;
        return confirmed ? 3 : 4;
    }
};

/// @brief Preserve distinct time, distance and risk statistics for both scenarios.
/// @param compare Include the proposed trajectory columns.
/// @return Complete CSV header line.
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

/// @brief Screen a member in an isolated worker, leaving a row even without an overlap.
/// @param[out] entry Member statistics, coverage and requested output records.
/// @param o Per-member settings to populate.
/// @param file Secondary ephemeris with optional covariance file.
/// @param a Shared nominal primary.
/// @param proposed Optional proposed primary over the same interval.
/// @param catalog Object radii and file locations.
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
            entry.delta = change(nominal, *alternative, o.window.require_full);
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
            entry.observe(s, o.request.method.has_value());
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

/// @brief Use at most the requested number of workers, with one immutable source for each primary.
/// @param o Common screening and output settings.
/// @param catalog Work limits, report ordering and member properties.
/// @param a Shared nominal primary.
/// @param proposed Optional alternative primary.
/// @param[in,out] files Ordered secondary files consumed by the workers.
/// @return Completed entries in the requested order, with filename tie breaking.
std::vector<Entry> execute(const Options& o, const Catalog& catalog, const Product& a,
                           const Product* proposed, std::vector<Object>& files) {
    std::vector<Entry> entries(files.size());
    std::atomic_size_t next{};
    std::size_t done{};
    std::mutex progress;
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    auto last = start;
    const auto work = [&] {
        while (true) {
            const auto i = next.fetch_add(1);
            if (i >= entries.size()) break;
            try {
                analyze(entries[i], o, std::move(files[i]), a, proposed, catalog);
            } catch (...) {
                entries[i].error = std::current_exception();
            }
            if (!catalog.progress) continue;
            std::lock_guard lock(progress);
            const auto now = Clock::now();
            if (++done == files.size() || done == 1 ||
                now - last >= std::chrono::milliseconds{250}) {
                const auto seconds = std::chrono::duration<double>(now - start).count();
                std::cerr << done << '/' << files.size() << "  " << (done * 100 / files.size())
                          << "%  ETA " << std::ceil(seconds * (files.size() - done) / done)
                          << " s\n";
                last = now;
            }
        }
    };
    std::vector<std::future<void>> workers;
    for (std::size_t i = 1; i < std::min(files.size(), catalog.jobs); ++i)
        workers.push_back(std::async(std::launch::async, work));
    work();
    for (auto& worker : workers)
        worker.get();
    std::set<std::string> seen;
    std::vector<IdentityKeys> keys;
    keys.reserve(entries.size());
    for (auto& entry : entries) {
        if (entry.error) std::rethrow_exception(entry.error);
        if (!seen.insert(entry.id).second) fail(2, "duplicate catalog object " + entry.id);
        keys.push_back(std::move(entry.keys));
    }
    const auto groups = identity_groups(keys);
    for (std::size_t i = 0; i < groups.size(); ++i)
        if (groups[i] != i)
            fail(2, "duplicate catalog object " + entries[i].id + " and " + entries[groups[i]].id);
    if (catalog.sort != "file")
        std::stable_sort(entries.begin(), entries.end(), [&](const Entry& x, const Entry& y) {
            if (catalog.sort == "review" && x.priority() != y.priority())
                return x.priority() < y.priority();
            if (catalog.sort == "tca") return x.tca && (!y.tca || *x.tca < *y.tca);
            if (catalog.sort == "miss") return x.miss && (!y.miss || *x.miss < *y.miss);
            return x.pc > y.pc;
        });
    return entries;
}
} // namespace

int run_catalog(Options o, Catalog catalog) {
    auto& primary = o.objects[0];
    const auto a = read_product(primary, primary.ephemeris.stem().string());
    std::optional<Product> proposed;
    IdentityDecision decision;
    if (catalog.proposed) {
        auto& path = *catalog.proposed;
        // Only an explicit --frame can change the GCRF default of a CSV proposal.
        path.frame = o.objects[1].frame;
        path.radius_m = primary.radius_m;
        proposed = read_product(path, primary.id);
        decision = compare_identity(a.identity, proposed->identity);
        if (decision.match == IdentityMatch::different)
            fail(2, "nominal and proposed spacecraft differ by " + std::string(decision.basis) +
                        " (" + a.id + " and " + proposed->id + ")");
        if (decision.match == IdentityMatch::indeterminate) {
            if (a.identity.format != ProductFormat::csv &&
                proposed->identity.format != ProductFormat::csv)
                fail(2, "cannot verify the same spacecraft for " + a.id + " and " + proposed->id +
                            ". Supply a common catalog or international designator.");
            decision.basis = "caller_assumed";
        }
    }
    const auto match = decision.match == IdentityMatch::same ? "same" : "indeterminate";
    std::vector<std::string> ignored;
    auto files = members(catalog.directory, o.objects[1], ignored);
    auto entries = execute(o, catalog, a, proposed ? &*proposed : nullptr, files);
    json::List rows;
    std::string csv = headings(proposed.has_value());
    std::size_t confirmed{}, incomplete{}, missing{}, clipped{}, added{}, removed{}, unresolved{};
    for (auto& entry : entries) {
        confirmed += entry.confirmed;
        unresolved += entry.unresolved;
        incomplete += !entry.finished;
        missing += entry.missing;
        clipped += entry.clipped;
        added += entry.delta == "introduced";
        removed += entry.delta == "removed";
        if (o.json || o.output) rows.push_back(std::move(entry.data));
        if (o.output) {
            csv += entry.csv;
            if (proposed) csv += "," + std::string(match) + "," + std::string(decision.basis);
            csv += '\n';
        }
    }
    using std::to_string;
    const auto summary = json::obj({{"confirmed_visits", to_string(confirmed)},
                                    {"unresolved_visits", to_string(unresolved)},
                                    {"incomplete_members", to_string(incomplete)},
                                    {"missing_pc", to_string(missing)},
                                    {"clipped_members", to_string(clipped)},
                                    {"introduced", to_string(added)},
                                    {"removed", to_string(removed)}});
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
                          {"complete", json::flag(!incomplete)},
                          {"members", count},
                          {"ignored", json::list(excluded)},
                          {"summary", summary},
                          {"sort", q(catalog.sort)},
                          {"requested_start", q(o.window.start)},
                          {"requested_stop", q(o.window.stop)},
                          {"require_full_coverage", json::flag(o.window.require_full)},
                          {"results", json::list(rows)}};
        if (proposed) {
            const auto& x = a.identity;
            const auto& y = proposed->identity;
            data["proposed_file"] = q(catalog.proposed->ephemeris.filename().string());
            data["identity_match"] = q(match);
            data["identity_basis"] = q(decision.basis);
            data["catalog"] = !x.catalog.empty() && x.catalog == y.catalog ? q(x.catalog) : "null";
            data["nominal_id"] = x.id.empty() ? "null" : q(x.id);
            data["proposed_id"] = y.id.empty() ? "null" : q(y.id);
            if (decision.basis == "international_designator")
                data["international_designator"] = q(x.keys().international);
        }
        const auto encoded = json::obj(data) + "\n";
        if (o.output)
            publish_report(
                *o.output,
                {{proposed ? "comparison.json" : "catalog.json", encoded}, {"summary.csv", csv}},
                encoded, o.html);
        if (o.json) std::cout << encoded;
    }
    if (!o.json) {
        std::cout << primary.id << " against " << count
                  << (files.size() == 1 ? " object" : " objects") << "   screen " << radius
                  << " m   " << (!incomplete ? "complete" : "incomplete") << '\n';
        if (proposed) {
            if (decision.match == IdentityMatch::same)
                std::cout << "Same spacecraft by " << decision.basis << " (" << a.id << " and "
                          << proposed->id << ")\n";
            else
                std::cout << "Caller assumes the same spacecraft. CSV has no provider ID.\n";
        }
        for (const auto& name : ignored)
            std::cout << "Ignored " << name << '\n';
        if (o.request.method && o.request.independent)
            std::cout << "Local Pc method " << method_id(*o.request.method) << '\n';
        std::cout << confirmed << " confirmed visits across paths, " << unresolved
                  << " unresolved visits, " << missing << " unavailable Pc, " << incomplete
                  << " incomplete members, " << clipped << " clipped windows\n";
        if (proposed) std::cout << added << " introduced, " << removed << " removed\n";
        if (!o.window.start.empty() || !o.window.stop.empty())
            std::cout << "Requested [" << o.window.start << ", " << o.window.stop << "]\n";
        std::size_t shown{};
        for (std::size_t i = 0; i < entries.size(); ++i) {
            if (catalog.top && i >= catalog.top && !entries[i].attention()) continue;
            std::cout << entries[i].text;
            ++shown;
        }
        if (shown < entries.size())
            std::cout << entries.size() - shown << " additional members hidden by --top\n";
        if (o.output) std::cout << "Results in " << o.output->string() << '\n';
    }
    return incomplete ? 4 : 0;
}
} // namespace conjkit::case_io::pair
