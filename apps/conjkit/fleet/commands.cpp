/**
 * @file commands.cpp
 * @brief Parse fleet and TraCSS controls and publish complete offline reports.
 * @author Watson
 */
#include "fleet/commands.hpp"
#include "fleet/report.hpp"
#include "fleet/screening.hpp"
#include "benchmark/comparison.hpp"
#include "publication.hpp"
#include "inputs/trajectory.hpp"
#include "yaml_fields.hpp"
#include "common/commands.hpp"
#include <algorithm>
#include <iostream>

namespace conjkit::case_io::tracss {
namespace {
using namespace json;

/// @brief Show input units, defaults and reporting semantics for a fleet operation.
/// @param benchmark Whether a saved inventory is being scored.
void usage(bool benchmark) {
    if (benchmark)
        std::cout << R"(conjkit benchmark tracss --results DIR --reference FILE.csv[.gz] [options]
  --results DIR               Saved fleet report in EME2000 with absolute epochs
  --reference FILE            CSieve event key in CSV or gzip format
  --match-window-s S          Maximum |TCA difference| for association (default 1 s)
  --covariance-units m2|km2   Compare reference UVW position covariance in these units
Exit 5 flags missing or extra events, directional differences or Pc threshold changes.
The association window does not define numerical agreement.
)";
    else
        std::cout << R"(conjkit fleet DIR [options]
Find each local minimum in the screening volume for every distinct object pair.
Read CSV, OEM and KVN OCM recursively. Pair A.csv with A_cov.csv by filename.
  --start T --stop T          UTC or shared elapsed seconds, clipped to usable samples
  --require-full-coverage     Report incomplete coverage if requested limits are clipped
  --frame GCRF|EME2000        CSV axes or required provider frame
  --max-gap-s S               Maximum original sample spacing (default 60 s)
  --screen-radius-m M         Spherical screen (default 10000 m)
  --volumes FILE              Per-object id,u_km,v_km,w_km,radius_m CSV, half widths
                              List each screened ID. Blank widths mean secondary-only.
  --tracss                    Use the Jan 1–8 2025 UTC noon window and OD age <14 days
  --radius-m M                Uniform radius of each object
  --combined-radius-m M       Combined radius of every pair
  --radii FILE                Per-object YAML catalog of radii in meters
  --independent               Assert independent state errors for local 2D Pc
  --compute-pc MODE           when_available (default), required or never
  --pc-method NAME            disk (default), elrod, foster or principal_circle
  --covariance-policy NAME    cara (method defaults) or strict (no clipping)
  --min-speed-mps V           Minimum relative speed for Pc (default 1 m/s)
  --jobs N --progress         Search workers (default 1) and progress on stderr
  --tile-s S                  Search partition duration (default 600 s, minimum 1 s)
)";
    std::cout << R"(  --out NEW_DIR [--html | --open]   Save inventory and optional offline viewer
  --json --quiet --explain --config FILE
Exit 4 includes pairs without a shared interval and missing required Pc.
)";
}

/// @brief Decode switches before any input or output stream is opened.
/// @param benchmark True for the CSieve comparison.
/// @param args Remaining tokens after command names.
/// @return A validated request with explicit physical assumptions.
Settings parse_settings(bool benchmark, std::span<const std::string> args) {
    Settings s;
    auto& o = s.options;
    o.request.sphere.radius_m = 10000;
    std::string compute = "when_available", method;
    std::set<std::string> seen;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const auto& key = args[i];
        if (!key.starts_with("--")) {
            if (benchmark || !s.folder.empty()) fail(Exit::usage, "unexpected argument " + key);
            s.folder = key;
            continue;
        }
        if (!seen.insert(key).second) fail(Exit::usage, "duplicate option " + key);
        const auto value = [&]() -> const std::string& {
            if (++i == args.size() || args[i].starts_with("--") || args[i].empty())
                fail(Exit::usage, "missing value for " + key);
            return args[i];
        };
        const auto field = [&] {
            yaml::Field f;
            f.path = key;
            f.value = value();
            return f;
        };
        if (key == "--json")
            o.json = true;
        else if (key == "--out")
            o.output = value();
        else if (key == "--html")
            o.html = true;
        else if (key == "--explain")
            o.explain = true;
        else if (benchmark) {
            if (key == "--results")
                s.folder = value();
            else if (key == "--reference")
                s.reference = value();
            else if (key == "--match-window-s")
                s.tolerance = field().real();
            else if (key == "--covariance-units") {
                const auto& unit = value();
                if (unit != "m2" && unit != "km2") fail(Exit::usage, "expected m2 or km2");
                s.scale = unit == "m2" ? 1. : 1.e6;
            } else
                fail(Exit::usage, "unknown benchmark option " + key);
        } else if (key == "--frame")
            o.objects[0].frame = pair::frame(value());
        else if (key == "--max-gap-s")
            o.max_gap = pair::gap(field().real(true));
        else if (key == "--screen-radius-m")
            o.request.sphere.radius_m = field().real(true);
        else if (key == "--start")
            o.window.start = value();
        else if (key == "--stop")
            o.window.stop = value();
        else if (key == "--require-full-coverage")
            o.window.require_full = true;
        else if (key == "--compute-pc")
            compute = value();
        else if (key == "--pc-method")
            method = value();
        else if (key == "--covariance-policy") {
            const auto& policy = value();
            if (policy == "strict")
                o.request.covariance_policy = pc::CovariancePolicy::strict;
            else if (policy != "cara")
                fail(Exit::usage, "--covariance-policy must be cara or strict");
        } else if (key == "--min-speed-mps")
            o.request.minimum_speed_mps = field().real(true);
        else if (key == "--radius-m")
            s.radius = field().real(true);
        else if (key == "--combined-radius-m")
            s.radius = field().real(true) * .5;
        else if (key == "--radii")
            s.radii = value();
        else if (key == "--volumes")
            s.volumes = value();
        else if (key == "--tracss")
            s.official = true;
        else if (key == "--independent")
            o.request.independent = true;
        else if (key == "--progress")
            s.progress = true;
        else if (key == "--jobs")
            s.jobs = field().integer(1, 256);
        else if (key == "--tile-s")
            s.tile_ns = field().integer(1, 86400) * 1000000000LL;
        else
            fail(Exit::usage, "unknown fleet option " + key);
    }
    if (o.html && !o.output) fail(Exit::usage, "--html requires --out NEW_DIR");
    if (benchmark) {
        if (s.folder.empty() || s.reference.empty())
            fail(Exit::usage, "benchmark tracss requires --results and --reference");
        if (s.tolerance < 0) fail(Exit::usage, "--match-window-s cannot be negative");
        return s;
    }
    if (s.folder.empty()) fail(Exit::usage, "fleet needs an ephemeris directory");
    if (s.official) {
        if (!o.window.start.empty() || !o.window.stop.empty() ||
            o.request.sphere.radius_m != 10000 || o.objects[0].frame == ReferenceFrame::gcrf)
            fail(Exit::usage,
                 "--tracss fixes the UTC window, EME2000 frame and 10 km spherical radius");
        o.window.start = "2025-01-01T12:00:00Z";
        o.window.stop = "2025-01-08T12:00:00Z";
        o.objects[0].frame = ReferenceFrame::eme2000;
    }
    if (o.window.require_full && o.window.start.empty() && o.window.stop.empty())
        fail(Exit::usage, "--require-full-coverage needs --start or --stop");
    if (!s.volumes.empty() && seen.contains("--screen-radius-m"))
        fail(Exit::usage, "choose --volumes or --screen-radius-m");
    if (seen.count("--radius-m") + seen.count("--combined-radius-m") + seen.count("--radii") +
            seen.count("--volumes") >
        1)
        fail(Exit::usage, "choose one source of object radii", Remedy::radii);
    if (s.radius && (!(*s.radius > 0.) || 2 * *s.radius > o.request.sphere.radius_m))
        fail(Exit::usage, "combined radius must be positive and within the screen", Remedy::radii);
    pair::policy(o, compute, method);
    if (o.require_pc &&
        (!o.request.independent || (!s.radius && s.radii.empty() && s.volumes.empty())))
        fail(Exit::usage, "required Pc needs --independent and a source of radii",
             Remedy::dependence);
    return s;
}

/// @brief Print key counts without truncating the stored inventory.
/// @param benchmark Select benchmark metrics.
/// @param summary Serialized scalar values.
void describe(bool benchmark, const Object& summary) {
    const auto show = [&](const char* key) { return summary.at(key); };
    if (benchmark)
        std::cout << show("matched") << " matched, " << show("missing") << " missing, "
                  << show("extra") << " extra, " << show("criteria_mismatches")
                  << " directional mismatches\n"
                  << show("pc_compared") << " Pc comparisons, " << show("pc_threshold_flips")
                  << " events across a Pc threshold\n";
    else
        std::cout << show("sources") << " trajectories, " << show("pairs") << " overlapping pairs, "
                  << show("events") << " local minima, " << show("pc_available") << " with Pc\n"
                  << show("unavailable_intervals") << " unavailable intervals, "
                  << show("unresolved") << " unresolved classifications\n";
    if (show("clipped") != "0" || show("outside_window") != "0" || show("excluded_od_age") != "0")
        std::cout << "Trajectory coverage restricted to available overlap. " << show("clipped")
                  << " clipped, " << show("outside_window") << " outside the window, "
                  << show("excluded_od_age") << " excluded by OD age.\n";
    if (show("no_overlap_pairs") == "null")
        std::cout << "This saved fleet run did not count pairs without time overlap.\n";
    else if (show("no_overlap_pairs") != "0")
        std::cout << show("no_overlap_pairs") << " pairs without a shared time interval.\n";
    if (!benchmark && show("pc_remediated") != "0")
        std::cout << show("pc_remediated") << " Pc estimates used a projected variance floor\n";
    if (show("complete") == "false") std::cout << "Incomplete evidence. See --json for details.\n";
}
} // namespace

Exit run(bool benchmark, std::span<const std::string> args) {
    if (benchmark && !args.empty() && args.front() == "tracss")
        args = args.subspan(1);
    else if (benchmark && (args.empty() || (args.front() != "--help" && args.front() != "-h")))
        fail(Exit::usage, "expected benchmark tracss");
    if (args.size() == 1 && (args[0] == "--help" || args[0] == "-h")) {
        usage(benchmark);
        return Exit::success;
    }
    const auto s = parse_settings(benchmark, args);
    std::optional<Publication> tx;
    std::ofstream rows;
    digest::Sha256 checksum;
    if (s.options.output) {
        tx.emplace(*s.options.output);
        rows.exceptions(std::ios::badbit | std::ios::failbit);
        rows.open(benchmark ? tx->comparison() : tx->rows(), std::ios::binary);
    }
    const auto append = [&](std::string_view line) {
        if (!tx) return;
        rows << line;
        checksum.update(std::as_bytes(std::span(line)));
    };
    auto summary =
        benchmark ? benchmark_fleet(s, append) : screen_fleet(s, [&](const Event& event) {
            if (tx) append(encode(event) + "\n");
        });
    summary["build"] = q(version());
    if (tx) {
        rows.close();
        if (benchmark)
            tx->seal_comparison(checksum.finish());
        else
            tx->seal_rows(checksum.finish());
    }
    const auto data = obj(summary) + "\n";
    if (tx) {
        Object files{{benchmark ? "benchmark.json" : "fleet.json", data}};
        if (s.options.html) files["index.html"] = render(data);
        tx->commit(files);
    }
    if (s.options.json)
        std::cout << data;
    else
        describe(benchmark, summary);
    if (summary.at("complete") == "false") return Exit::incomplete;
    if (benchmark &&
        (summary.at("missing") != "0" || summary.at("extra") != "0" ||
         summary.at("criteria_mismatches") != "0" || summary.at("pc_threshold_flips") != "0"))
        return Exit::disagreement;
    return Exit::success;
}
} // namespace conjkit::case_io::tracss
