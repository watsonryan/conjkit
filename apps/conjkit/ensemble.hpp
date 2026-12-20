/**
 * @file ensemble.hpp
 * @brief Read paired trajectory realizations in manifest order.
 * @author Watson
 */
#pragma once

#include <conjkit/trajectory_mc.hpp>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace conjkit::case_io::pair {
struct Options;

/// @brief Caller-supplied draws of the joint trajectory distribution.
struct Ensemble {
    std::vector<std::string> ids; ///< Trial identifiers in manifest order.
    trajectory_mc::Source source; ///< Decode and normalize one pair per sequential draw.

    /// @brief Recover the time basis from the first decoded pair without rereading files.
    /// @return True for elapsed seconds, false for absolute epochs, absent before decoding.
    std::optional<bool> relative() const;
};

/// @brief Validate a trial manifest and resolve paths relative to its directory.
/// @param manifest YAML file with one primary and one secondary per trial.
/// @param o Shared time bounds, frame, and maximum spacing between samples.
/// @return Ordered trial IDs and a source that owns its inputs.
Ensemble read_ensemble(const std::filesystem::path& manifest, const Options& o);
} // namespace conjkit::case_io::pair
