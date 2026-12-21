/**
 * @file epoch_text.hpp
 * @brief Share exact time parsing and line-specific failures between the trajectory readers.
 * @author Watson
 */
#pragma once
#include <conjkit/io/readers.hpp>

#include <cstddef>
#include <string>
#include <string_view>

namespace conjkit::io::detail {
/**
 * @brief Abort decoding with a source location.
 * @param line One-based source line, or zero for a fault of the whole input.
 * @param reason Diagnostic for the rejected field or structure.
 * @throws ParseError Always.
 */
[[noreturn]] inline void fail(std::size_t line, std::string reason) {
    throw ParseError{line, std::move(reason)};
}

/// @brief Describe the UTC coverage of a table for an epoch outside it.
/// @param table Pinned UTC schedule.
/// @return Diagnostic naming the first covered day and the first excluded day.
[[nodiscard]] std::string utc_error(OffsetTable table);

/**
 * @brief Parse a signed decimal time directly in integer nanoseconds.
 * @param clock Convention of the text.
 * @param field Timestamp as written.
 * @param table Pinned UTC schedule, used only for UTC labels.
 * @param line Source line reported with a failure.
 * @param context Words placed before the reason, such as the name of the format.
 * @return Absolute TAI time or elapsed time from the shared origin.
 * @throws ParseError For malformed text or an epoch outside the table.
 */
Instant epoch(Clock clock, std::string_view field, OffsetTable table, std::size_t line,
              std::string_view context = {});
} // namespace conjkit::io::detail
