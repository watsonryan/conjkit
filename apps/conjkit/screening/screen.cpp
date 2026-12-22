/**
 * @file screen.cpp
 * @brief Parse trajectory commands and dispatch the requested screening methods.
 * @author Watson
 */
#include "screening/screen.hpp"
#include "screening/catalog.hpp"
#include "screening/report.hpp"
#include "inputs/trajectory.hpp"
#include "probability/pc.hpp"
#include "probability/trajectory_mc.hpp"
#include "json.hpp"
#include "yaml_fields.hpp"
#include <iostream>

namespace conjkit::case_io::pair {
namespace {
using json::fail;
using yaml::Field;

/// @brief Print only the switches applicable to the selected command.
/// @param command Trajectory subcommand whose usage is requested.
void usage(std::string_view command) {
    const bool batch = command == "catalog" || command == "compare-trajectories";
    if (command == "screen")
        std::cout << R"(conjkit screen A.oem B.oem --screen-radius-m M [options]
conjkit screen A.csv B.csv --screen-radius-m M [options]
conjkit screen encounter.yaml [--json] [--out NEW_DIR]
)";
    if (command == "pc")
        std::cout
            << R"(conjkit pc A.oem B.oem --primary-radius-m M --secondary-radius-m M --independent [options]
conjkit pc encounter.yaml [--methods LIST] [--json] [--out NEW_DIR]

conjkit pc A.csv B.csv --method trajectory_mc --factors modes.yaml [options]
conjkit pc trials.yaml --method ensemble [--iid] [options]

  Both window methods require --primary-radius-m and --secondary-radius-m.
  --factors FILE               Joint state-error columns for both paths at all source knots
  --iid                        Assert independent, identically distributed ensemble draws
  --ephemeris-model MODEL      full-state (default), cara (orbital) or position-only
                               Applies only to ephemeris entry counts, including in all
  --method auto                Select a local estimator and report eligibility
  --methods LIST               Ordered list (default foster,elrod,disk,principal_circle)
                               Also mc, ephemeris or all. Window methods run separately.
  --trials N --seed N          Fixed Monte Carlo controls (defaults 8192 and 1)
)";
    if (command == "catalog") std::cout << "conjkit catalog A.oem --against DIR [options]\n";
    if (command == "compare-trajectories")
        std::cout
            << R"(conjkit compare-trajectories nominal.oem proposed.oem --against DIR [options]

  --proposed-covariance FILE   Separate covariance CSV for the proposed trajectory
Supply both paths for the same object with maneuvers already included.
OEM and OCM inputs need a common identifier. If either input is CSV,
the caller assumes both paths describe the same spacecraft.
Each comparison uses the time interval shared by both paths and the secondary.
)";
    if (batch)
        std::cout << R"(
  --against DIR                Read CSV, OEM, OCM, XML and KVN files directly in DIR
  --radii FILE                 YAML secondary radii keyed by OEM/OCM ID or CSV stem
                               Use instead of a uniform --secondary-radius-m.
  --sort file|pc|miss|tca      Order results (Pc descending, miss or time ascending)
  --review                     Prioritize unresolved coverage, new visits and missing Pc
  --top N                      Limit console rows only, preserving unresolved evidence
  --jobs N --progress          Bound workers (default 1) and show ETA on stderr
  Pair B.csv, B.oem or B.ocm with B_cov.csv if there is no embedded covariance.
  An OCM with a separate covariance file must have exactly one segment.
)";
    if (command != "screen")
        std::cout << "\n  --screen-radius-m M          Screening radius in meters (default 1000)\n";
    std::cout << R"(
  --primary-radius-m M         Physical radius of A
  --secondary-radius-m M       Physical radius of each secondary
  --primary-covariance FILE    Separate covariance CSV for A
)";
    if (!batch) std::cout << "  --secondary-covariance FILE  Separate covariance CSV for B\n";
    std::cout
        << R"(  --max-gap-s S                Maximum original sample spacing in seconds (default 60)
  --frame GCRF|EME2000         CSV frame or required OEM/OCM frame (CSV default GCRF)
  --independent                Assert independent Gaussian errors for local plane Pc
  --covariance-policy POLICY   cara (method defaults) or strict (disable remediation)
  --start TIME --stop TIME     Requested interval in UTC or shared elapsed seconds
  --require-full-coverage      Treat clipped coverage as incomplete
  --config FILE                Read reusable defaults and command options
  --explain                    Show assumptions and reasons for missing results
  --quiet                      Suppress routine text and progress
  --html | --open              Save offline HTML with --out, optionally open it
)";
    if (command != "pc")
        std::cout
            << R"(  --pc-method METHOD           disk (default), elrod, foster, principal_circle
  --compute-pc MODE            when_available (default), required, never
)";
    std::cout << R"(  --min-speed-mps SPEED        Minimum speed for local Pc (default 1)
  --json                       Write the full result to standard output
  --out NEW_DIR                Publish JSON, CSV and checksums)";
    if (!batch) std::cout << " plus a range SVG";
    std::cout << R"(

Input: OEM 2.0 KVN/XML, OCM 3.0 KVN or CSV t_s,x_m,y_m,z_m[,vx_mps,vy_mps,vz_mps].
Use a shared elapsed origin or replace t_s with tai_ns or utc for absolute time.
Use strictly increasing state epochs across segments. To mix CSV with OEM or OCM,
use absolute epochs and matching inertial axes.
Local 2D Pc needs both radii, velocities, covariance support and --independent.
Only the overlap is screened. Exit 4 indicates missing or unresolved required work.
)";
}

/// @brief Split positional files from options, rejecting repeated or missing arguments.
struct Arguments {
    std::vector<std::string> files;           ///< Positional input paths, in order.
    std::map<std::string, std::string> flags; ///< Named options, consumed once.

    /// @brief Parse the command tokens before interpreting any paths.
    /// @param args Command options and positional arguments.
    explicit Arguments(std::span<const std::string> args) {
        for (std::size_t i = 0; i < args.size(); ++i) {
            const auto& key = args[i];
            if (!key.starts_with("--")) {
                files.push_back(key);
                continue;
            }
            std::string value = "true";
            if (key != "--json" && key != "--independent" && key != "--require-full-coverage" &&
                key != "--iid" && key != "--html" && key != "--explain" && key != "--review" &&
                key != "--progress") {
                if (++i == args.size() || args[i].empty() || args[i].starts_with("--"))
                    fail(Exit::usage, "missing value for " + key);
                value = args[i];
            }
            if (!flags.emplace(key, value).second) fail(Exit::usage, "duplicate option " + key);
        }
    }
};

/// @brief Enforce positive bounds on worker, sample and rendering budgets.
/// @param key Option name for diagnostics.
/// @param value Base-ten input token.
/// @param low Inclusive lower limit.
/// @param high Inclusive upper limit.
/// @return Validated unsigned value.
std::uint64_t count(const std::string& key, const std::string& value, std::uint64_t low,
                    std::uint64_t high) {
    Field field;
    field.path = key;
    field.value = value;
    return field.integer(low, high);
}

/// @brief Consume directory options, leaving the common input and screening settings.
/// @param[in,out] args Parsed command with catalog-specific options removed on return.
/// @param compare Whether a proposed primary is also required.
/// @return Selected members, controls and optional proposal.
Catalog directory(Arguments& args, bool compare) {
    Catalog targets;
    auto path = args.flags.extract("--against");
    if (!path) fail(Exit::usage, "missing --against DIR");
    targets.directory = path.mapped();
    if (args.files.size() != (compare ? 2u : 1u))
        fail(Exit::usage, compare ? "supply nominal and proposed trajectories"
                                  : "supply one primary trajectory");
    if (compare) {
        auto& replacement = targets.proposed.emplace();
        replacement.ephemeris = args.files[1];
        if (auto node = args.flags.extract("--proposed-covariance"); node)
            replacement.covariance = node.mapped();
    }
    if (auto node = args.flags.extract("--radii"); node) {
        if (args.flags.contains("--secondary-radius-m"))
            fail(Exit::usage, "choose --radii or --secondary-radius-m", Remedy::radii);
        targets.radii = read_radii(node.mapped());
        if (targets.radii->empty())
            fail(Exit::usage, "empty secondary radius catalog", Remedy::radii);
    }
    if (auto node = args.flags.extract("--jobs"); node)
        targets.jobs = count(node.key(), node.mapped(), 1, 256);
    if (auto node = args.flags.extract("--top"); node)
        targets.top = count(node.key(), node.mapped(), 1, SIZE_MAX);
    targets.progress = args.flags.erase("--progress");
    if (auto order = args.flags.extract("--sort"); order) {
        targets.sort = order.mapped();
        if (targets.sort != "file" && targets.sort != "miss" && targets.sort != "pc" &&
            targets.sort != "tca")
            fail(Exit::usage, "expected --sort file, miss, pc or tca");
        if (args.flags.contains("--review")) fail(Exit::usage, "choose --review or --sort");
    }
    if (args.flags.erase("--review")) targets.sort = "review";
    return targets;
}

/// @brief Apply direct trajectory options shared by all four commands.
/// @param[in,out] o Destination for paths, physical properties and screen limits.
/// @param args Remaining options and original file arguments.
/// @param command Subcommand controlling the supported options and default radius.
/// @param batch Whether the secondary comes from a directory.
void direct(Options& o, const Arguments& args, std::string_view command, bool batch) {
    o.objects[0].ephemeris = args.files[0];
    if (!batch) o.objects[1].ephemeris = args.files[1];
    std::string compute = "when_available", selected;
    for (const auto& [key, v] : args.flags) {
        const auto positive = [&] {
            Field f;
            f.value = v;
            f.path = key;
            return f.real(true);
        };
        if (key == "--screen-radius-m")
            o.request.sphere.radius_m = positive();
        else if (key == "--primary-radius-m")
            o.objects[0].radius_m = positive();
        else if (key == "--secondary-radius-m")
            o.objects[1].radius_m = positive();
        else if (key == "--primary-covariance")
            o.objects[0].covariance = v;
        else if (!batch && key == "--secondary-covariance")
            o.objects[1].covariance = v;
        else if (key == "--max-gap-s")
            o.max_gap = gap(positive());
        else if (key == "--frame")
            o.objects[0].frame = o.objects[1].frame = frame(v);
        else if (key == "--min-speed-mps")
            o.request.minimum_speed_mps = positive();
        else if (key == "--pc-method" && command != "pc")
            selected = v;
        else if (key == "--compute-pc" && command != "pc")
            compute = v;
        else if (key == "--independent")
            o.request.independent = true;
        else
            fail(Exit::usage, "unknown option " + key + " for " + std::string(command));
    }
    if (!args.flags.contains("--screen-radius-m")) {
        if (command == "screen") fail(Exit::usage, "missing --screen-radius-m", Remedy::radii);
        o.request.sphere.radius_m = 1000.;
    }
    policy(o, compute, selected);
}
} // namespace

pair_screen::Result evaluate(const Options& options, const Inputs& inputs) {
    auto result = pair_screen::evaluate(inputs.ledger, options.request);
    if (!result) fail(Exit::usage, "invalid pair, physical model or screening parameters");
    // A hit in the overlap proves an encounter. Exclusion needs the entire required window.
    if (options.window.require_full && !inputs.full) {
        using enum pair_screen::Decision;
        result->complete = false;
        if (result->decision == outside) result->decision = indeterminate;
        if (result->contact == outside) result->contact = indeterminate;
    }
    return std::move(*result);
}

bool complete(const Options& o, const pair_screen::Result& r) {
    if (!r.complete || r.contact == pair_screen::Decision::indeterminate) return false;
    if (!o.require_pc || !o.selection.empty()) return true;
    if (!o.request.methods.empty()) {
        return !r.visits.empty() && std::ranges::all_of(r.visits, [&](const auto& v) {
            return v.estimates.size() == o.request.methods.size() &&
                   std::ranges::all_of(v.estimates, [](const auto& e) { return e.pc.has_value(); });
        });
    }
    return std::ranges::all_of(r.visits, [](const auto& v) { return v.pc.has_value(); });
}

Exit run(std::string_view command, std::span<const std::string> tokens) {
    if (tokens.size() == 1 && (tokens.front() == "--help" || tokens.front() == "-h")) {
        usage(command);
        return Exit::success;
    }
    Arguments args(tokens);
    Options o;
    if (auto node = args.flags.extract("--covariance-policy"); node) {
        if (node.mapped() == "strict")
            o.request.covariance_policy = pc::CovariancePolicy::strict;
        else if (node.mapped() != "cara")
            fail(Exit::usage, "--covariance-policy must be cara or strict");
    }
    o.json = args.flags.erase("--json") != 0;
    if (auto node = args.flags.extract("--out"); node) o.output = node.mapped();
    o.html = args.flags.erase("--html");
    if (o.html && !o.output) fail(Exit::usage, "--html and --open need --out NEW_DIR");
    o.explain = args.flags.erase("--explain");
    if (auto node = args.flags.extract("--start"); node) o.window.start = node.mapped();
    if (auto node = args.flags.extract("--stop"); node) o.window.stop = node.mapped();
    o.window.require_full = args.flags.erase("--require-full-coverage");
    if (o.window.require_full && o.window.start.empty() && o.window.stop.empty())
        fail(Exit::usage, "--require-full-coverage needs --start or --stop");
    if (command == "catalog" || command == "compare-trajectories") {
        auto targets = directory(args, command == "compare-trajectories");
        direct(o, args, command, true);
        return run_catalog(std::move(o), std::move(targets));
    }
    if (command == "pc") {
        o.pc_command = true;
        o.selection = "foster,elrod,disk,principal_circle";
        if (auto node = args.flags.extract("--method"); node) {
            if (args.flags.contains("--methods") || node.mapped().contains(','))
                fail(Exit::usage, "use --method NAME or --methods LIST");
            o.selection = node.mapped();
        }
        if (auto node = args.flags.extract("--methods"); node) o.selection = node.mapped();
        if (auto node = args.flags.extract("--ephemeris-model"); node) {
            o.ephemeris_model = node.mapped();
            if (o.ephemeris_model != "full-state" && o.ephemeris_model != "position-only" &&
                o.ephemeris_model != "cara")
                fail(Exit::usage, "--ephemeris-model must be full-state, cara or position-only");
        }
        if (auto node = args.flags.extract("--trials"); node) {
            o.trials = count(node.key(), node.mapped(), 1, 1000000);
            o.sampling_controls = true;
        }
        if (auto node = args.flags.extract("--seed"); node) {
            o.seed = count(node.key(), node.mapped(), 0, UINT64_MAX);
            o.sampling_controls = true;
        }
        const bool ensemble = o.selection == "ensemble";
        if (ensemble || o.selection == "trajectory_mc") {
            if (!o.ephemeris_model.empty())
                fail(Exit::usage, "--ephemeris-model requires ephemeris");
            if (args.files.size() != (ensemble ? 1u : 2u))
                fail(Exit::usage, ensemble ? "ensemble requires one trial manifest"
                                           : "trajectory_mc requires two nominal trajectory files");
            if (ensemble && o.sampling_controls)
                fail(Exit::usage,
                     "ensemble uses every supplied draw and accepts no seed or trial count");
            const bool iid = ensemble && args.flags.erase("--iid");
            std::filesystem::path factors;
            if (!ensemble) {
                auto field = args.flags.extract("--factors");
                if (!field)
                    fail(Exit::usage, "trajectory_mc requires --factors with joint error columns");
                factors = field.mapped();
            }
            for (const auto& [key, value] : args.flags)
                if (key != "--primary-radius-m" && key != "--secondary-radius-m" &&
                    key != "--max-gap-s" && key != "--frame")
                    fail(Exit::usage, key + " is incompatible with " + o.selection);
            direct(o, args, command, ensemble);
            return window_mc(o, factors, iid);
        }
    }
    if (args.files.size() == 1) {
        if (!args.flags.empty())
            fail(Exit::usage,
                 "put screening options in YAML, unexpected " + args.flags.begin()->first);
        configure_pair(args.files.front(), o);
    } else if (args.files.size() == 2)
        direct(o, args, command, false);
    else
        fail(Exit::usage, "supply two trajectory files or one pair YAML");
    if (command == "pc") {
        if (!o.request.method) fail(Exit::usage, "pc conflicts with compute_pc=never");
        o.request.method.reset();
        o.require_pc = true;
        select_methods(o);
    }
    bind_radii(o);
    const auto inputs = load_inputs(o.objects, o.max_gap, o.window);
    const auto result = evaluate(o, inputs);
    bool finished = complete(o, result);
    std::string text, analysis;
    if (!o.selection.empty()) analysis = advanced(o, inputs, result, finished, text);
    report(o, inputs, result, finished, analysis);
    if (!o.json && !text.empty()) std::cout << text << '\n';
    return finished ? Exit::success : Exit::incomplete;
}
} // namespace conjkit::case_io::pair
