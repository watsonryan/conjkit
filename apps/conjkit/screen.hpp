/**
 * @file screen.hpp
 * @brief Adapt two ephemerides and scenario options to a Conjkit pair screen.
 * @author Watson
 */
#pragma once
#include <conjkit/pair_screen.hpp>
#include <cmath>
#include <expected>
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

/// @brief Optional analysis interval in the source time convention.
struct Window {
    /// @brief Requested lower time limit, empty for the start of the overlap.
    std::string start, stop; ///< UTC labels or shared elapsed seconds.
    bool require_full{};     ///< Fail if a requested boundary lacks support.
};

/// @brief Simultaneous original observations for a two-body orbital distribution.
struct OrbitalAnchor {
    Instant epoch;                          ///< Common measured epoch in the selected window.
    std::array<CartesianState, 2> states;   ///< Original states in the common inertial frame.
    std::array<Covariance6, 2> covariances; ///< Original matrices in the same frame.
};

/// @brief Normalized pair owned by the application.
struct Inputs {
    trajectory::Ledger ledger; ///< Ordered common timeline with nominal motion bounds.
    bool relative;             ///< True for shared elapsed seconds, false for absolute TAI.
    bool full{true};           ///< Both requested bounds fall within the overlap.
    /// @brief First requested instant before clipping.
    std::optional<Instant> requested_start{}, requested_stop{}; ///< Requested time limits.
    /// @brief Original orbital distribution or the reason a measured pair is unavailable.
    std::expected<OrbitalAnchor, std::string_view> anchor{std::unexpected("not_requested")};
};

/// @brief Read, validate and normalize the two sources on their common interval.
/// @param objects Files and optional metadata. Missing labels are filled on return.
/// @param max_gap Largest accepted original state spacing.
/// @return The common ledger and its time convention.
/// @param window Requested limits in the original time convention.
/// @param orbital Retain a simultaneous state and covariance sample for orbital sampling.
Inputs load_inputs(std::array<Object, 2>& objects, std::chrono::nanoseconds max_gap,
                   const Window& window = {}, bool orbital = false);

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
    Window window{};                             ///< Original requested horizon before clipping.
    bool pc_command{};                           ///< Collect the ordered comparison format.
    bool html{};                                 ///< Include an interactive report when saving.
    bool explain{};          ///< Include assumptions and next steps for unavailable results.
    std::string selection{}; ///< Additional estimator names for the pc command.
    std::vector<std::string_view> analysis_methods{}; ///< Ordered stable method IDs.
    std::size_t trials{8192};                         ///< Fixed number of sampled trials.
    std::uint64_t seed{1};                            ///< Reproducible simulation seed.
    bool sampling_controls{};                         ///< Caller specified trials or seed.
    bool orbital{}; ///< Retain the first common measured orbital distribution.
};

/// @brief Resolve a circular method by CLI name or stable registry ID.
pair_screen::Method parse_method(std::string_view text);

/// @brief Select a local estimator and its availability requirement.
/// @param[out] o Receiver of the requested policy.
/// @param policy Evaluation mode.
/// @param selected Estimator or empty for disk.
void policy(Options& o, std::string_view policy, std::string_view selected);

/// @brief Read per-object hard-body radii.
/// @param path YAML object catalog.
/// @return Radius in meters keyed by object identifier.
std::map<std::string, double> read_radii(const std::filesystem::path& path);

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

/// @brief Bounded display samples of the normalized trajectory in the inertial and RTN frames.
/// @param inputs Common track grid and time convention.
/// @param result Visit markers used alongside the display mesh.
/// @return JSON array of sampled states with explicit breaks.
std::string trace(const Inputs& inputs, const pair_screen::Result& result);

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
/// @param analysis Supplemental Pc analysis as JSON or an empty string.
void report(const Options& options, const Inputs& inputs, const pair_screen::Result& result,
            bool complete, const std::string& analysis);

/// @brief Directory of secondary tracks and an optional replacement for the primary.
struct Catalog {
    std::filesystem::path directory; ///< Nonrecursive directory of ephemerides.
    std::optional<Object> proposed;  ///< Supplied alternative for the same primary.
    std::optional<std::map<std::string, double>> radii; ///< Secondary radii by object ID.
    /// @brief Maximum number of concurrent catalog workers.
    std::size_t jobs{1}, top{}; ///< Worker bound and optional terminal row limit.
    std::string sort{"file"};   ///< Sort key, with filename as stable tie breaker.
    bool progress{};            ///< Write throughput and remaining time to stderr.
};

/// @brief Bind the two physical radii and check any required statistical assumptions.
/// @param[in,out] options Object radii and the numerical request to populate.
void bind_radii(Options& options);

/// @brief Load a pair YAML with source paths resolved against its own directory.
/// @param path Pair configuration file.
/// @return Validated screen settings with physical radii applied.
Options read_pair(const std::filesystem::path& path);

/// @brief Evaluate geometry and any requested methods on a normalized pair.
/// @param options Screening and probability settings.
/// @param inputs Normalized track pair.
/// @return Geometry and requested local estimates.
pair_screen::Result evaluate(const Options& options, const Inputs& inputs);

/// @brief Check geometry, nominal contact and all required probability estimates.
/// @param options Requested statistical evidence.
/// @param result Geometric classifications and local estimates.
/// @return Whether this stage succeeded before any supplemental analysis.
bool complete(const Options& options, const pair_screen::Result& result);

/// @brief Write the machine-readable pair result, including coverage and provenance.
/// @param options Settings and object identifiers.
/// @param inputs Normalized tracks and time convention.
/// @param result Screen outcomes including gaps.
/// @param finished Completion status after the required analyses.
/// @param analysis Supplemental Pc analysis as JSON or an empty string.
/// @param catalog Skip plotting samples for catalog members with no visits.
/// @return One serialized JSON report with a trailing newline.
std::string serialize(const Options& options, const Inputs& inputs,
                      const pair_screen::Result& result, bool finished,
                      const std::string& analysis = {}, bool catalog = false);

/// @brief Corrective advice for missing screening or probability evidence.
/// @param reason Diagnostic code or explanatory text.
/// @return Suggested checks for the reported issue.
std::string_view advice(std::string_view reason);

/// @brief Format one epoch for a human-readable report.
std::string timestamp(Instant t, bool relative);

/// @brief Name the screening decision independently of physical contact and completeness.
/// @param value Any-time screening classification.
/// @return Stable decision label.
std::string_view decision(pair_screen::Decision value);

/// @brief Name the nominal contact decision for two spheres independently of the screen radius.
/// @param result Pair screen with an optional physical contact decision.
/// @return Contact label, including when a physical radius was unavailable.
std::string_view contact(const pair_screen::Result& result);

/// @brief Screen each secondary, optionally comparing two versions of the primary.
/// @param options Shared screening settings and primary path.
/// @param catalog Directory, reporting controls and optional proposal.
/// @return Zero for complete work or four for unresolved required evidence.
int run_catalog(Options options, Catalog catalog);

/// @brief Run a trajectory command with the supplied argument tokens.
/// @param command Selected trajectory subcommand.
/// @param args Arguments following the subcommand.
/// @return Exit code indicating complete or partial classification.
int run(std::string_view command, std::span<const std::string> args);
} // namespace conjkit::case_io::pair
