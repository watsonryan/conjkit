/**
 * @file options.hpp
 * @brief Resolve physical and statistical settings for trajectory screens.
 * @author Watson
 */
#pragma once
#include "inputs/types.hpp"
#include <conjkit/pair_screen.hpp>
#include <array>
#include <chrono>
#include <cstdint>
#include <map>
#include <vector>

namespace conjkit::case_io::pair {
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
    std::string ephemeris_model{}; ///< Sampled, orbital or position-only entry model.
    bool sampling_controls{};      ///< Caller specified trials or seed.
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

/// @brief Apply the pair file to the command's existing output and analysis settings.
/// @param path Pair YAML document.
/// @param[in,out] o Settings for the pair.
void configure_pair(const std::filesystem::path& path, Options& o);

/// @brief Bind the two physical radii and check any required statistical assumptions.
/// @param[in,out] options Object radii and the numerical request to populate.
void bind_radii(Options& options);

/// @brief Load a pair YAML with source paths resolved against its own directory.
/// @param path Pair configuration file.
/// @return Validated screen settings with physical radii applied.
Options read_pair(const std::filesystem::path& path);
} // namespace conjkit::case_io::pair
