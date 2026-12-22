/**
 * @file catalog.cpp
 * @brief Screen a directory of trajectories against one primary or two versions of it.
 * @author Watson
 */
#include "screening/catalog.hpp"
#include "screening/compare.hpp"
#include "screening/options.hpp"
#include "inputs/identity.hpp"
#include "inputs/trajectory.hpp"
#include "viewer/viewer.hpp"
#include "json.hpp"
#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <future>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <utility>
#include <vector>

namespace conjkit::case_io::pair {
namespace {
namespace fs = std::filesystem;
using comparison::Entry;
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
    if (!fs::is_directory(directory, ec))
        fail(Exit::input, "unavailable catalog " + directory.string());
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
        if (!entry.is_regular_file()) fail(Exit::input, "expected regular file " + path.string());
        const auto stem = path.stem().string();
        if (ext == ".csv" && stem.ends_with("_cov")) {
            if (!covariance.emplace(stem.substr(0, stem.size() - 4), path).second)
                fail(Exit::usage, "duplicate covariance file for " + stem, Remedy::covariance);
        } else {
            if (!stems.insert(stem).second) fail(Exit::usage, "ambiguous catalog stem " + stem);
            files.push_back(defaults);
            files.back().ephemeris = path;
        }
    }
    if (files.empty())
        fail(Exit::usage, "no CSV, OEM, XML or KVN trajectories in " + directory.string());
    std::ranges::sort(files, {}, &Object::ephemeris);
    std::ranges::sort(ignored);
    for (auto& file : files) {
        if (auto node = covariance.extract(file.ephemeris.stem().string()); node)
            file.covariance = node.mapped();
    }
    if (!covariance.empty())
        fail(Exit::usage, "unmatched covariance " + covariance.begin()->second.string(),
             Remedy::covariance);
    return files;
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
                comparison::analyze(entries[i], o, std::move(files[i]), a, proposed, catalog);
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
        if (!seen.insert(entry.id).second)
            fail(Exit::usage, "duplicate catalog object " + entry.id);
        keys.push_back(std::move(entry.keys));
    }
    const auto groups = identity_groups(keys);
    for (std::size_t i = 0; i < groups.size(); ++i)
        if (groups[i] != i)
            fail(Exit::usage,
                 "duplicate catalog object " + entries[i].id + " and " + entries[groups[i]].id);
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

Exit run_catalog(Options o, Catalog catalog) {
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
        decision = comparison::require_same_primary(a, *proposed);
    }
    const auto match = decision.match == IdentityMatch::same ? "same" : "indeterminate";
    std::vector<std::string> ignored;
    auto files = members(catalog.directory, o.objects[1], ignored);
    auto entries = execute(o, catalog, a, proposed ? &*proposed : nullptr, files);
    json::List rows;
    std::string csv = comparison::headings(proposed.has_value());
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
    return incomplete ? Exit::incomplete : Exit::success;
}
} // namespace conjkit::case_io::pair
