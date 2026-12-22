/**
 * @file commands.hpp
 * @brief Dispatch method inventory and saved study commands.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include <span>
#include <string>

namespace conjkit::case_io {
/// @brief Run a study command and return its process status.
/// @param args Command name and all remaining arguments.
/// @return Exit code for the requested study operation.
Exit study_command(std::span<const std::string> args);
} // namespace conjkit::case_io
