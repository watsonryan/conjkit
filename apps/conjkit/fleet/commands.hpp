/**
 * @file commands.hpp
 * @brief Dispatch all-pairs screening and benchmark requests.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include <span>
#include <string>

namespace conjkit::case_io::tracss {
/// @brief Parse arguments, create an atomic output transaction and execute the request.
/// @param benchmark True to compare previously saved events.
/// @param args Arguments following fleet or benchmark.
/// @return CLI completion status.
Exit run(bool benchmark, std::span<const std::string> args);
} // namespace conjkit::case_io::tracss
