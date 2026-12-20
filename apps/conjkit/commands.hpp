/**
 * @file commands.hpp
 * @brief Prepare an invocation and provide standalone examples.
 * @author Watson
 */
#pragma once
#include <filesystem>
#include <string>
#include <vector>

namespace conjkit::case_io {
/// @brief Resolve configuration, output preferences and explicit browser launch requests.
struct Command {
    std::vector<std::string> args; ///< Validated tokens for the existing command handlers.
    bool quiet{};                  ///< Suppress human-readable summaries.
    bool explain{};                ///< Add corrective advice on errors.
    std::filesystem::path open;    ///< Local report to open after successful publication.
    /// @brief Merge reusable defaults before interpreting file arguments.
    /// @param raw Command name and unprocessed options.
    explicit Command(std::vector<std::string> raw);
};
/// @brief Create a fresh example directory or run the installed synthetic encounter.
/// @param args Initialization or demo command followed by the requested options.
/// @return Zero for setup or the completion status of the demonstration screen.
int example(const std::vector<std::string>& args);
/// @brief Build identity compiled into this executable.
/// @param identify_binary Include the installed executable digest when readable.
/// @return Program name, release, source revision and compiler identity.
std::string version(bool identify_binary = false);
} // namespace conjkit::case_io
