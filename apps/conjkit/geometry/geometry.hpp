/**
 * @file geometry.hpp
 * @brief Inspect one input or estimate the closest approach of two trajectories.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include <span>
#include <string>
#include <string_view>

namespace conjkit::case_io::pair {
/// @brief Read trajectories, check coverage and report the requested geometry.
/// @param command Either inspect or closest.
/// @param args Command arguments following the subcommand.
/// @return Zero for complete work or four for incomplete coverage or arithmetic.
Exit geometry(std::string_view command, std::span<const std::string> args);
} // namespace conjkit::case_io::pair
