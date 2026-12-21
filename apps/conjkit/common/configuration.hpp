/**
 * @file configuration.hpp
 * @brief Resolve shared switches and per-command configuration defaults.
 * @author Watson
 */
#pragma once
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

namespace conjkit::case_io {
/// @brief Ordered command tokens after removing the executable name.
using Args = std::vector<std::string>;

/// @brief Resolve configuration, output preferences and explicit browser launch requests.
struct Command {
    Args args;                  ///< Validated tokens for the existing command handlers.
    bool quiet{};               ///< Suppress human-readable summaries.
    bool explain{};             ///< Add corrective advice on errors.
    std::filesystem::path open; ///< Local report to open after successful publication.
    /// @brief Merge reusable defaults before interpreting file arguments.
    /// @param raw Command name and unprocessed options.
    explicit Command(Args raw);
};

/// @brief Consume a global toggle without concealing accidental duplicates.
/// @param[in,out] args Tokens with the matching switch removed on return.
/// @param key Exact switch spelling.
/// @return True when the switch was present.
bool take(Args& args, std::string_view key);

/// @brief Reject an absent value before passing it to the filesystem.
/// @param args Tokens in original order.
/// @param option Iterator pointing to an option that requires a value.
/// @return The nonempty value immediately following the option.
std::string argument(const Args& args, Args::const_iterator option);
} // namespace conjkit::case_io
