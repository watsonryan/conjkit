/**
 * @file commands.hpp
 * @brief Provide program information and the installed examples.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include <string>
#include <vector>

namespace conjkit::case_io {
/// @brief Create a fresh example directory or run the installed synthetic encounter.
/// @param tokens Initialization or demo command followed by the requested options.
/// @return Zero for setup or the completion status of the demonstration screen.
Exit example(const std::vector<std::string>& tokens);
/// @brief Build identity compiled into this executable.
/// @param identify_binary Include the installed executable digest when readable.
/// @return Program name, release, source revision and compiler identity.
std::string version(bool identify_binary = false);

/// @brief Print the command list and shared options.
void help();
} // namespace conjkit::case_io
