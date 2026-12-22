/**
 * @file messages.hpp
 * @brief Review a provider message or a sequence of updates for one conjunction.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include <span>
#include <string>
#include <string_view>

namespace conjkit::case_io {
/// @brief Read decoded evidence and optionally estimate an independent local disk probability.
/// @param command Either cdm or history.
/// @param args Tokens following the command name.
/// @return Zero on completion or four for missing requested calculations or excessive gaps.
Exit messages(std::string_view command, std::span<const std::string> args);
} // namespace conjkit::case_io
