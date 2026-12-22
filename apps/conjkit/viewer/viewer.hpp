/**
 * @file viewer.hpp
 * @brief Generate portable reports and open a local report on request.
 * @author Watson
 */
#pragma once
#include "publication.hpp"
#include <span>

namespace conjkit::case_io {
/// @brief Publish a checked output bundle with optional offline HTML.
/// @param directory New output directory.
/// @param files Original reports keyed by file name.
/// @param data Serialized report to embed.
/// @param html Whether to include an offline viewer in the checksum inventory.
void publish_report(const json::Path& directory, json::Object files, const std::string& data,
                    bool html);
/// @brief Render the verified scientific results in a previously saved directory.
/// @param directory Saved results and their integrity metadata.
/// @return Standalone report generated from verified inputs.
std::string render_report(const json::Path& directory);
/// @brief Pass an absolute local path to the operating system's document viewer.
/// @param document Published HTML file to open.
void open_report(const json::Path& document);
/// @brief Render a saved result or print the command syntax.
/// @param args Render command and its options.
/// @return Zero after publication or a help request.
Exit render_command(std::span<const std::string> args);
} // namespace conjkit::case_io
