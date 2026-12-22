/**
 * @file publication.hpp
 * @brief Stage an offline result directory and index rows by their scientific keys.
 * @author Watson
 */
#pragma once
#include "json.hpp"

namespace conjkit::case_io {
/// @brief One private sibling directory. Unpublished files are removed on destruction.
class Publication {
  public:
    /// @brief Reserve a new staging directory beside an unused destination.
    /// @param destination Directory to publish by rename.
    explicit Publication(const json::Path& destination);
    ~Publication();
    Publication(const Publication&) = delete;
    Publication& operator=(const Publication&) = delete;
    /// @brief Write the remaining files and publish the directory in a single rename.
    /// @param files Serialized payloads other than the streamed result file.
    /// @param seal Add the final checksum inventory for a study.
    void commit(const json::Object& files, bool seal = true);
    /// @brief Discard an uncommitted directory. Safe after an earlier rollback.
    void rollback() noexcept;
    /// @return Location of the staged row stream.
    [[nodiscard]] json::Path rows() const { return temp_ / "results.jsonl"; }
    /// @brief Record the digest of the closed row stream.
    /// @param checksum Digest of all lines including their final newlines.
    void seal_rows(const digest::Hash& checksum);
    /// @return Staging location for a streamed benchmark comparison table.
    [[nodiscard]] json::Path comparison() const { return temp_ / "comparison.csv"; }
    /// @brief Add a completed comparison table to the checksum inventory.
    /// @param checksum Digest of the exact table bytes.
    void seal_comparison(const digest::Hash& checksum) {
        sums_["comparison.csv"] = json::q(digest::hex(checksum));
    }

  private:
    json::Path destination_; ///< Caller-selected publication path.
    json::Path temp_;        ///< Owned staging directory until commit.
    json::Object sums_;      ///< Payload digests in filename order.
};

/// @brief Spool rows in execution order and digest them in canonical key order.
class RowFile {
  public:
    /// @brief Open the staging file for a single study.
    /// @param tx Transaction that owns the file.
    explicit RowFile(Publication& tx);
    /// @brief Stage one exact JSON line, retaining only the key and file range.
    /// @param key Unique scientific row key.
    /// @param value Serialized row without its newline.
    void append(const std::string& key, const std::string& value);
    /// @brief Close the file and hash the same sorted object used by the v1 reader.
    /// @return Hexadecimal scientific digest.
    [[nodiscard]] std::string finish();
    /// @brief Close an unfinished stream before rolling back the directory.
    void discard() noexcept;

  private:
    /// @brief Byte range of one serialized row, excluding the newline.
    struct Range {
        std::streampos offset; ///< Byte position in the binary file.
        std::size_t length;    ///< Exact length of the JSON object.
    };
    Publication& tx_;                    ///< Enclosing directory transaction.
    std::ofstream output_;               ///< One append-only stream.
    digest::Sha256 digest_;              ///< Checksum of the file in delivery order.
    std::map<std::string, Range> index_; ///< Positions sorted by scientific key.
};
} // namespace conjkit::case_io
