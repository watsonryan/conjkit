/**
 * @file commands.cpp
 * @brief Read command defaults and run installed examples without a source checkout.
 * @author Watson
 */
#include "commands.hpp"
#include "resources.hpp"
#include "screen.hpp"
#include "viewer.hpp"
#include "yaml_fields.hpp"
#include <algorithm>
#include <iostream>
#include <random>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif

namespace conjkit::case_io {
namespace {
/// @brief Ordered command tokens after removing the executable name.
using Args = std::vector<std::string>;
using json::fail;
using json::Path;
using namespace std::string_literals;

/// @brief Consume a global toggle without concealing accidental duplicates.
/// @param[in,out] args Tokens with the matching switch removed on return.
/// @param key Exact switch spelling.
/// @return True when the switch was present.
bool take(Args& args, std::string_view key) {
    const auto count = std::erase(args, key);
    if (count > 1) fail(2, "duplicate option " + std::string(key));
    return count != 0;
}

/// @brief Test for an exact option token.
/// @param args Parsed or original command tokens.
/// @param name Option spelling including both leading hyphens.
/// @return True if any token matches exactly.
bool has(const Args& args, std::string_view name) {
    return std::ranges::find(args, name) != args.end();
}

/// @brief Reject an absent value before passing it to the filesystem.
/// @param args Tokens in original order.
/// @param option Iterator pointing to an option that requires a value.
/// @return The nonempty value immediately following the option.
std::string argument(const Args& args, Args::const_iterator option) {
    if (option + 1 == args.end() || option[1].empty() || option[1].starts_with("--"))
        fail(2, "missing value for " + *option);
    return option[1];
}

/// @brief Load an explicit YAML file, with CLI over command settings over defaults.
/// @details Files cannot request browser launches or choose output paths.
/// @param[in,out] args Command tokens augmented with applicable settings.
void configure(Args& args) {
    const auto pos = std::ranges::find(args, "--config");
    if (pos == args.end()) return;
    const Path path = argument(args, pos);
    args.erase(pos, pos + 2);
    if (args.empty() || has(args, "--config")) fail(2, "supply one command and one --config");
    const yaml::Document config(path.string(), json::bytes(path));
    const std::initializer_list<std::string_view> sections{
        "defaults", "screen", "catalog",  "compare-trajectories", "pc", "cdm", "history", "inspect",
        "closest",  "fleet",  "benchmark"};
    config.root.object(sections);
    const auto first = std::ranges::find_if(
        args, [](const auto& arg) { return arg != "--quiet" && arg != "--open"; });
    if (first == args.end()) fail(2, "missing command");
    const auto command = *first;
    const std::set<std::string> flags{"--iid",      "--independent", "--require-full-coverage",
                                      "--progress", "--review",      "--tracss",
                                      "--explain",  "--quiet",       "--json",
                                      "--html",     "--open"};
    const auto option = [](std::string key) {
        std::ranges::replace(key, '_', '-');
        return "--" + key;
    };
    // The trajectory commands distinguish a pair document by arity, regardless of its suffix.
    std::size_t files{};
    for (auto it = first + 1; it != args.end(); ++it) {
        if (!it->starts_with("--"))
            ++files;
        else if (!flags.contains(*it) && it + 1 != args.end())
            ++it;
    }
    const auto ensemble = [&] {
        for (const auto& key : {"--method", "--methods"}) {
            const auto pos = std::ranges::find(args, key);
            if (pos != args.end()) return argument(args, pos) == "ensemble";
        }
        for (const auto& section : {"pc", "defaults"})
            if (config.root.keys.contains(section))
                for (const auto& key : {"method", "methods"})
                    if (config.root[section].keys.contains(key))
                        return config.root[section][key].value == "ensemble";
        return false;
    };
    const bool pair = files == 1 && (command == "screen" || (command == "pc" && !ensemble()));
    const bool predictions = command == "history" && has(args, "--predictions");
    const std::set<std::string> output{"json", "quiet", "explain", "html"};
    const std::set<std::string> window{"start", "stop", "require_full_coverage"};
    const std::set<std::string> methods{"method",  "methods", "trials",         "seed",
                                        "factors", "iid",     "ephemeris_model"};
    const auto accepts = [&](std::string_view target, const std::string& key, bool shared) {
        const bool batch = target == "catalog" || target == "compare-trajectories";
        const bool geometry = target == "closest" || target == "inspect";
        const bool tracks = batch || target == "screen" || target == "pc";
        if (output.contains(key)) return key != "html" || !geometry;
        if (window.contains(key)) return tracks || geometry || target == "fleet";
        if (target == "benchmark")
            return !shared && (key == "match_window_s" || key == "covariance_units");
        if (target == "fleet" && key == "covariance_policy") return true;
        if (target == "fleet")
            return key == "frame" || key == "max_gap_s" || key == "screen_radius_m" ||
                   key == "pc_method" || key == "compute_pc" || key == "min_speed_mps" ||
                   key == "radii" || key == "jobs" || key == "progress" ||
                   (!shared &&
                    (key == "radius_m" || key == "independent" || key == "combined_radius_m" ||
                     key == "tile_s" || key == "tracss" || key == "volumes"));
        if (methods.contains(key)) return target == "pc";
        if (target == "cdm" || target == "history") {
            // A trajectory model cannot assert independence for a provider message.
            // History measures creation gaps, distinct from trajectory sampling intervals.
            if (key == "independent") return !shared;
            return key == "radius_m" || (target == "history" && (key == "max_tca_shift_s" ||
                                                                 (key == "max_gap_s" && !shared)));
        }
        if (key == "frame" || key == "max_gap_s") return tracks || geometry;
        if (key == "covariance") return target == "inspect";
        if (!tracks) return false;
        if (key == "covariance_policy") return true;
        if (key == "secondary_covariance") return !batch;
        if (key == "proposed_covariance") return target == "compare-trajectories";
        if (key == "compute_pc" || key == "pc_method") return target != "pc";
        if (key == "primary_radius_m" || key == "secondary_radius_m" || key == "screen_radius_m" ||
            key == "independent" || key == "primary_covariance" || key == "min_speed_mps")
            return true;
        return batch && (key == "radii" || key == "jobs" || key == "progress" || key == "sort" ||
                         key == "top" || key == "review");
    };
    // Equivalent selectors replace each other across layers, but conflict within one layer.
    const std::map<std::string, std::string> alternative{
        {"method", "methods"}, {"methods", "method"},           {"sort", "review"},
        {"review", "sort"},    {"radii", "secondary_radius_m"}, {"secondary_radius_m", "radii"}};
    const auto active = config.root.keys.contains(command) ? &config.root[command] : nullptr;
    std::string ignored;
    for (const auto& [section, index] : config.root.keys) {
        const auto& source = config.root.items[index];
        if (source.type != yaml::Field::Form::object) source.fail("expected_mapping");
        const bool shared = section == "defaults";
        for (const auto& [key, i] : source.keys) {
            const auto& item = source.items[i];
            // Validate every section, including unknown defaults unused by this invocation.
            if (std::ranges::none_of(sections,
                                     [&](auto name) { return accepts(name, key, false); }))
                item.fail("unknown_field");
            if (!shared && !accepts(section, key, false)) item.fail("unsupported_option");
            const auto other = alternative.find(key);
            if (other != alternative.end() && source.keys.contains(other->second))
                item.fail("conflicting_options");
            if (shared ? !accepts(command, key, true) : section != command) continue;
            const auto overridden = [&](const auto& name) {
                return has(args, option(name)) || (shared && active && active->keys.contains(name));
            };
            if (overridden(key) || (other != alternative.end() && overridden(other->second)))
                continue;
            const auto arg = option(key);
            const bool toggle = flags.contains(arg);
            const bool enabled = !toggle || item.flag();
            if (!toggle && (item.value.empty() || item.value.starts_with("--") ||
                            item.value.find('\0') != std::string::npos))
                item.fail("expected_option_value");
            if ((pair && !output.contains(key) && !window.contains(key) &&
                 !methods.contains(key)) ||
                (predictions && (key == "independent" || key == "radius_m"))) {
                ignored += " " + key;
                continue;
            }
            if (!enabled) continue;
            args.push_back(arg);
            if (toggle) continue;
            if (key == "radii" || key == "volumes" || key == "factors" ||
                key.ends_with("covariance"))
                args.push_back((path.parent_path() / item.text()).string());
            else
                args.push_back(item.value);
        }
    }
    if (!ignored.empty() && !has(args, "--quiet"))
        std::cerr << "Using pair YAML settings. Ignored direct-file configuration keys" << ignored
                  << '\n';
}

/// @brief Editable settings for direct files from the initializer.
constexpr auto defaults = R"(# @file conjkit.yaml
# @brief Settings for the bundled synthetic pair. Review before reuse.
# @author Watson
defaults:
  screen_radius_m: 100
  primary_radius_m: 2
  secondary_radius_m: 3
  independent: true
  max_gap_s: 10
screen:
  pc_method: disk
pc:
  methods: foster,elrod,disk
catalog:
  sort: pc
  jobs: 2
)";
/// @brief Publish the sample inputs together without replacing an existing file.
/// @param path Fresh directory for the synthetic pair and configuration files.
void initialize(const Path& path) {
    Publication(path).commit({{"encounter.yaml", resources::encounter},
                              {"A.oem", resources::primary},
                              {"B.oem", resources::secondary},
                              {"conjkit.yaml", defaults}},
                             false);
}
} // namespace

std::string version(bool identify_binary) {
    auto value = "conjkit "s + resources::build;
    if (!identify_binary) return value;
    Path executable;
#ifdef __APPLE__
    std::uint32_t length{};
    _NSGetExecutablePath(nullptr, &length);
    std::vector<char> path(length);
    if (length && _NSGetExecutablePath(path.data(), &length) == 0) executable = path.data();
#elif defined(__linux__)
    executable = "/proc/self/exe";
#endif
    if (!executable.empty()) {
        try {
            return value + "\nSHA-256 " + json::hash(json::bytes(executable));
        } catch (const Diagnostic&) {
            // Execution may be allowed without permission to read the installed file.
        }
    }
    return value + "\nExecutable digest unavailable";
}

Command::Command(Args raw) : args(std::move(raw)) {
    if (args.empty()) return;
    configure(args);
    if (take(args, "--quiet")) {
        take(args, "--progress");
        quiet = !has(args, "--json");
    }
    if (args.empty()) fail(2, "missing command");
    explain = has(args, "--explain");
    const bool launch = take(args, "--open");
    if (args.empty()) fail(2, "missing command");
    const auto command = args.front();
    if (command == "demo" && !has(args, "--out") && !has(args, "--help") && !has(args, "-h"))
        args.insert(args.end(), {"--out", "conjkit-demo"});
    if (launch) {
        const auto out = std::ranges::find(args, "--out");
        if (out == args.end()) fail(2, "--open needs --out NEW_DIR");
        open = Path(argument(args, out)) / "index.html";
        if (command == "render" || command == "demo") return;
        if (command != "fleet" && command != "benchmark" && command != "pc" &&
            command != "catalog" && command != "compare-trajectories" && command != "screen" &&
            command != "cdm" && command != "history")
            fail(2, "this command has no interactive report");
        if (!has(args, "--html")) args.emplace_back("--html");
    }
}

/// @brief Dispatch setup and demo requests after resolving global switches.
/// @param tokens Command and local arguments, including any requested output location.
/// @return Completion status of setup or the bundled screen.
int example(const Args& tokens) {
    Args args(tokens.begin() + 1, tokens.end());
    const bool demo = tokens.front() == "demo";
    if (args.size() == 1 && (args.front() == "--help" || args.front() == "-h")) {
        std::cout
            << "conjkit init [NEW_DIR]     Write editable OEM, pair and defaults files\n"
               "conjkit demo [--out NEW_DIR] [--open] [--json]   Run the synthetic encounter\n";
        return 0;
    }
    const bool machine = take(args, "--json");
    Path target = "conjkit-example";
    if (args.size() == 2 && args[0] == "--out")
        target = argument(args, args.begin());
    else if (!demo && args.size() == 1 && !args[0].starts_with("--"))
        target = args.front();
    else if (demo || !args.empty())
        fail(2, "see conjkit init --help or conjkit demo --help");
    if (!demo) {
        initialize(target);
        if (machine)
            std::cout << json::obj({{"directory", json::q(target.string())}}) << '\n';
        else
            std::cout << "Run conjkit screen \"" << (target / "encounter.yaml").string() << "\"\n";
        return 0;
    }
    const auto tmp = std::filesystem::temp_directory_path() /
                     ("conjkit-demo-" + std::to_string(std::random_device{}()));
    initialize(tmp);
    /// @brief Own only the private inputs created by this invocation.
    struct Scratch {
        const Path& dir; ///< Temporary synthetic files.
        ~Scratch() {
            std::error_code ec;
            std::filesystem::remove_all(dir, ec);
        }
    } cleanup{tmp};
    Args request{(tmp / "encounter.yaml").string(), "--out", target.string(), "--html"};
    if (machine) request.emplace_back("--json");
    return pair::run("screen", request);
}
} // namespace conjkit::case_io
