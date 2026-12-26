/**
 * @file configuration.cpp
 * @brief Apply YAML defaults and validate global options before dispatch.
 * @author Watson
 */
#include "common/configuration.hpp"
#include "json.hpp"
#include "yaml_fields.hpp"
#include <algorithm>
#include <iostream>
#include <map>
#include <set>

namespace conjkit::case_io {
using json::fail;
using json::Path;

bool take(Args& args, std::string_view key) {
    const auto count = std::erase(args, key);
    if (count > 1) fail(Exit::usage, "duplicate option " + std::string(key));
    return count != 0;
}

std::string argument(const Args& args, Args::const_iterator option) {
    if (option + 1 == args.end() || option[1].empty() || option[1].starts_with("--"))
        fail(Exit::usage, "missing value for " + *option);
    return option[1];
}

namespace {
/// @brief Test for an exact option token.
/// @param args Parsed or original command tokens.
/// @param name Option spelling including both leading hyphens.
/// @return True if any token matches exactly.
bool has(const Args& args, std::string_view name) {
    return std::ranges::find(args, name) != args.end();
}

/// @brief Load an explicit YAML file, with CLI over command settings over defaults.
/// @details Files cannot request browser launches or choose output paths.
/// @param[in,out] args Command tokens augmented with applicable settings.
void configure(Args& args) {
    const auto config_flag = std::ranges::find(args, "--config");
    if (config_flag == args.end()) return;
    const Path path = argument(args, config_flag);
    args.erase(config_flag, config_flag + 2);
    if (args.empty() || has(args, "--config"))
        fail(Exit::usage, "supply one command and one --config");
    const yaml::Document config(path.string(), json::bytes(path));
    const std::initializer_list<std::string_view> sections{
        "defaults", "screen", "catalog",  "compare-trajectories", "pc", "cdm", "history", "inspect",
        "closest",  "fleet",  "benchmark"};
    config.root.object(sections);
    const auto first = std::ranges::find_if(
        args, [](const auto& arg) { return arg != "--quiet" && arg != "--open"; });
    if (first == args.end()) fail(Exit::usage, "missing command");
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
        if (target == "benchmark") return key == "match_window_s" || key == "covariance_units";
        if (target == "fleet" && key == "covariance_policy") return true;
        if (target == "fleet")
            return key == "frame" || key == "max_gap_s" || key == "screen_radius_m" ||
                   key == "pc_method" || key == "compute_pc" || key == "min_speed_mps" ||
                   key == "radii" || key == "jobs" || key == "progress" || key == "volumes" ||
                   key == "combined_radius_m" || key == "tile_s" || key == "tracss" ||
                   (!shared && (key == "radius_m" || key == "independent"));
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
            if ((pair && !output.contains(key) && !window.contains(key) && !methods.contains(key) &&
                 key != "covariance_policy") ||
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
} // namespace

Command::Command(Args raw) : args(std::move(raw)) {
    if (args.empty()) return;
    configure(args);
    if (take(args, "--quiet")) {
        take(args, "--progress");
        quiet = !has(args, "--json");
    }
    if (args.empty()) fail(Exit::usage, "missing command");
    explain = has(args, "--explain");
    const bool launch = take(args, "--open");
    if (args.empty()) fail(Exit::usage, "missing command");
    const auto command = args.front();
    if (command == "demo" && !has(args, "--out") && !has(args, "--help") && !has(args, "-h"))
        args.insert(args.end(), {"--out", "conjkit-demo"});
    if (launch) {
        const auto out = std::ranges::find(args, "--out");
        if (out == args.end()) fail(Exit::usage, "--open needs --out NEW_DIR");
        open = Path(argument(args, out)) / "index.html";
        if (command == "render" || command == "demo") return;
        if (command != "fleet" && command != "benchmark" && command != "pc" &&
            command != "catalog" && command != "compare-trajectories" && command != "screen" &&
            command != "cdm" && command != "history")
            fail(Exit::usage, "this command has no interactive report");
        if (!has(args, "--html")) args.emplace_back("--html");
    }
}
} // namespace conjkit::case_io
