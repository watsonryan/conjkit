/**
 * @file screen.hpp
 * @brief Adapt two ephemerides and scenario options to a Conjkit pair screen.
 * @author Watson
 */
#pragma once
#include <conjkit/pair_screen.hpp>
#include <cmath>
#include <filesystem>
#include <map>
#include <numeric>
#include <string>

namespace conjkit::case_io::pair {
/// @brief File and physical properties of one object.
struct Object {
    std::filesystem::path ephemeris;     ///< Original source file.
    std::string id;                      ///< Caller label, or the original ID when omitted.
    std::optional<double> radius_m;      ///< Physical radius in meters.
    std::optional<ReferenceFrame> frame; ///< CSV axes or required OEM frame.
    std::optional<std::filesystem::path> covariance; ///< Associated covariance series.
};

/// @brief Normalized pair owned by the application.
struct Inputs {
    trajectory::Ledger ledger; ///< Ordered common timeline with nominal motion bounds.
    bool relative;             ///< True for shared elapsed seconds, false for absolute TAI.
};

/// @brief Read, validate and normalize the two sources on their common interval.
/// @param objects Files and optional metadata. Missing labels are filled on return.
/// @param max_gap Largest accepted original state spacing.
/// @return The common ledger and its time convention.
Inputs load_inputs(std::array<Object, 2>& objects, std::chrono::nanoseconds max_gap);

/// @brief Format an absolute epoch when covered by the frozen offset schedule.
/// @param t Absolute TAI instant.
/// @return UTC label with nanosecond precision if covered.
std::optional<std::string> utc_label(Instant t);

/// @brief Parsed selection for the command and its reports.
struct Options {
    std::array<Object, 2> objects{};                            ///< Primary followed by secondary.
    std::chrono::nanoseconds max_gap{std::chrono::seconds{60}}; ///< Original source spacing.
    pair_screen::Request request{}; ///< Numerical parameters and explicit assumptions.
    bool require_pc{};              ///< Treat missing visit probability as incomplete work.
    bool json{};                    ///< Emit one JSON record instead of text.
    std::optional<std::filesystem::path> output; ///< Optional new results directory.
};

/// @brief Resolve the persistent registry name of a supported circular method.
/// @param method Selected estimator.
/// @return Version-independent method identifier.
std::string_view method_id(pair_screen::Method method);

/// @brief Round the subnanosecond TCA estimate for display within its certified bracket.
/// @param visit Visit with an established TCA bracket.
/// @return Display epoch, falling back to the integer midpoint if refinement is unavailable.
inline Instant display_time(const pair_screen::Visit& visit) {
    const auto midpoint = std::midpoint(visit.tca->earliest().tai_ns, visit.tca->latest().tai_ns);
    return {midpoint + std::llround(visit.tca_offset_ns.value_or(0.))};
}

/// @brief Plot the nominal separation on the overlapping interval without bridging gaps.
/// @param options Screening threshold and display options.
/// @param inputs Interpolants and time basis.
/// @param result Retained visits and unclassified spans.
/// @return Self-contained SVG.
std::string plot(const Options& options, const Inputs& inputs, const pair_screen::Result& result);

/// @brief Print a summary and optionally publish the full report.
/// @param options Parsed input and output options.
/// @param inputs Normalized trajectories.
/// @param result Numerical screen and optional probability results.
/// @param complete All requested geometry and required probabilities available.
void report(const Options& options, const Inputs& inputs, const pair_screen::Result& result,
            bool complete);

/// @brief Directory of secondary tracks and an optional replacement for the primary.
struct Catalog {
    std::filesystem::path directory; ///< Nonrecursive directory of ephemerides.
    std::optional<Object> proposed;  ///< Supplied alternative for the same primary.
    std::optional<std::map<std::string, double>> radii; ///< Secondary radii by object ID.
};

/// @brief Bind the two physical radii and check any required statistical assumptions.
void bind_radii(Options& options);

/// @brief Evaluate geometry and any requested methods on a normalized pair.
pair_screen::Result evaluate(const Options& options, const Inputs& inputs);

/// @brief Check geometry, nominal contact and all required probability estimates.
bool complete(const Options& options, const pair_screen::Result& result);

/// @brief Write the machine-readable pair result, including coverage and provenance.
std::string serialize(const Options& options, const Inputs& inputs,
                      const pair_screen::Result& result, bool finished);

/// @brief Format one epoch for a human-readable report.
std::string timestamp(Instant t, bool relative);

/// @brief Name the screening decision independently of physical contact.
std::string_view decision(pair_screen::Decision value);

/// @brief Name the nominal physical contact decision for two spherical objects.
std::string_view contact(const pair_screen::Result& result);

/// @brief Screen each secondary, optionally comparing two versions of the primary.
int run_catalog(Options options, Catalog catalog);

/// @brief Run a trajectory command with the supplied argument tokens.
/// @param command Selected trajectory subcommand.
/// @param args Arguments following the subcommand.
/// @return Exit code indicating complete or partial classification.
int run(std::string_view command, std::span<const std::string> args);
} // namespace conjkit::case_io::pair
