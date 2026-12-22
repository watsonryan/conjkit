/**
 * @file records.hpp
 * @brief Private contracts for the CLI input, publication and saved-study adapters.
 * @author Watson
 */
#pragma once
#include "json.hpp"

namespace conjkit::case_io {
/// @brief Saved results indexed independently of the original serialization order.
struct Saved {
    json::Object files;      ///< Authenticated payloads, for lossless reassessment.
    json::Document manifest; ///< Frozen configuration.
    json::Document coverage; ///< Parsed inventory metadata.
    json::Object rows;       ///< Storage keys and exact original lines.
    std::map<std::string, json::Document> logical_rows; ///< Cross-run comparison keys.
};

/// @brief Native work counters and the published scientific identity.
struct Receipt {
    study::StreamSummary work; ///< Reconciled attempts, mandatory rows and gaps.
    std::string scientific;    ///< Digest of the sorted result object.
};

/// @brief Serialize the prepared input, prior to any numerical calculation.
json::Object manifest(const Case& c, const study::PreparedStudy& prepared);
/// @brief Commit one study to a new run directory.
Receipt run(const Case& c, const study::PreparedStudy& p, const json::Path& dest, bool stream);
/// @brief Validate the files, their keys and their scientific coverage before use.
Saved load(const json::Path& dir);
/// @brief Reapply a diagnostic policy using the original study and a separate cutoff.
void reassess(Saved saved, const json::Path& policy, const std::string& asof,
              const json::Path& dest);
/// @brief Identify a row independent of source revision for comparison across runs.
std::string logical(const json::Value& row);
/// @brief Map a native status to its v1 token.
std::string status(study::Status value);
/// @brief Digest the resolved numerical settings.
std::string configuration(const json::Value& model);
/// @brief Identify an exact local visit for storage.
std::string visit_scope(const json::Value& visit);
/// @brief Bind all versioned inputs and scientific settings to one row.
std::string storage(const json::Value& row, const std::string& config, bool current);
/// @brief Reconstruct the configured diagnostic comparisons from recorded scalar values.
std::string assessment(const std::string& policy, std::optional<std::int64_t> epoch,
                       const json::Object& rows, const json::Value& model);
} // namespace conjkit::case_io
