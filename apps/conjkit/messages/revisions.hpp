/**
 * @file revisions.hpp
 * @brief Share revision data and report fields between CDM and prediction histories.
 * @author Watson
 */
#pragma once
#include "json.hpp"
#include <conjkit/encounter.hpp>
#include <conjkit/io/products.hpp>
#include <conjkit/plane.hpp>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

/// @brief CDM and orbit prediction data for the message review commands.
namespace conjkit::case_io::revision {
/// @brief CLI inputs for a single CDM or one ordered history.
struct Options {
    std::optional<std::filesystem::path> predictions; ///< Dated references to pair YAML files.
    std::vector<std::filesystem::path> files;         ///< CDM paths after directory expansion.
    std::optional<std::filesystem::path> output;      ///< New result directory.
    std::optional<double> radius;  ///< Override for the combined hard-body radius in meters.
    std::optional<double> max_gap; ///< Optional maximum creation gap in seconds.
    double max_shift{60.};         ///< Maximum span of all reported TCA estimates in seconds.
    bool independent{};            ///< Request a local Gaussian estimate with independent errors.
    bool json{};                   ///< Emit machine-readable output.
    bool explain{};                ///< Include model assumptions.
    bool html{};                   ///< Publish the offline report.
};

/// @brief One original observation and its separately computed quantities.
struct Row {
    io::Cdm source;                           ///< Provider values in SI plus exact evidence.
    std::optional<double> miss{};             ///< Provider distance in meters, rounded for display.
    std::optional<double> provider_pc{};      ///< Rounded probability for comparison.
    std::optional<double> radius{};           ///< Combined HBR in meters, if known.
    std::optional<double> creation_gap{};     ///< Seconds since the preceding update.
    std::optional<double> tca_shift{};        ///< Change in reported TCA in seconds.
    bool gap{};                               ///< Creation interval exceeds the requested limit.
    std::string_view status{"provider_only"}; ///< Local estimate status or specific failure.
    std::optional<encounter::Prepared> geometry{}; ///< Local straight-line solution.
    std::optional<double> local_pc{};              ///< Estimated disk probability.
    std::optional<double> difference{};            ///< Local minus reported Pc.
};

/// @brief Results to publish for a single message or a sequence of revisions.
struct Report {
    bool complete;       ///< All requested comparisons succeeded and no gaps exceeded the limit.
    json::Object fields; ///< Command-specific JSON fields.
    std::string table;   ///< CSV summary for publication.
    std::string text;    ///< Human-readable summary.
    std::vector<std::string> notes; ///< Interpretation and troubleshooting guidance.
};

/// @brief Decode by content, retaining the source path and line for malformed inputs.
/// @param file Input KVN or XML file.
/// @param o Radius override and command options.
/// @param history Require distinct subjects for a revision comparison.
/// @return Decoded provider row before local estimation.
Row read_message(const std::filesystem::path& file, const Options& o, bool history);

/// @brief Estimate optional local probabilities and summarize the ordered CDMs.
/// @param[in,out] rows Decoded messages and any local estimates.
/// @param o Requested probability and reporting options.
/// @param history Whether to include revision guidance and a history heading.
/// @return Report with provider values and any requested local comparisons.
Report cdm_report(std::span<Row> rows, const Options& o, bool history);

/// @brief Serialize only known measurements, keeping missing values explicit.
/// @param x Optional numeric evidence.
/// @return JSON number or null.
std::string scalar(std::optional<double> x);

/// @brief Serialized numbers or blank fields when evidence is unavailable.
/// @param x Optional numeric evidence.
/// @return CSV scalar.
std::string cell(std::optional<double> x);

/// @brief Restore the provider's coordinate label without transforming the state.
/// @param axes Decoded frame identifier.
/// @return Provider frame name.
std::string_view frame(io::Frame axes);

/// @brief Use the same projected axes and covariance representation as a pair screen.
/// @param p Projected mean and covariance.
/// @return JSON encounter plane.
std::string plane_json(const pc::Plane& p);
} // namespace conjkit::case_io::revision
