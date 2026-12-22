/**
 * @file shards.hpp
 * @brief Assign complete pair timelines to workers and verify their screening results.
 * @author Watson
 */
#pragma once

#include <conjkit/digest.hpp>
#include <conjkit/index.hpp>

#include <memory>
#include <string_view>
#include <variant>

namespace conjkit::orbital_fleet {
struct Plan;
}

/// @brief Fleet partitions and replay checks for the coordinator.
namespace conjkit::shards {

/// @brief One assignment covering consecutive pair ordinals and all their time slabs.
struct Task {
    digest::Hash snapshot{};  ///< Hash of the input plan and caller's revision context.
    std::size_t ordinal{};    ///< Zero-based shard number.
    std::size_t begin_pair{}; ///< First pair in fleet traversal order.
    std::size_t end_pair{};   ///< Exclusive upper limit in pair units.
};

/// @brief Indexed worker response, preserving every non-outside row.
struct Packet {
    Task task;                             ///< Original request.
    index::Coverage coverage;              ///< Work counts over this shard only.
    std::vector<fleet::Record> candidates; ///< Retained rows in exhaustive pair then slab order.
    digest::Hash checksum{};               ///< Digest over request, coverage and retained records.
};

/// @brief Hash the assignment, coverage counts and retained records.
/// @param packet Worker response in canonical traversal order.
/// @return SHA-256 digest for corruption detection. Authentication is external.
[[nodiscard]] digest::Hash fingerprint(const Packet& packet) noexcept;

/// @brief Reasons to reject a job before reconciliation.
enum class Error {
    missing_context, ///< The caller supplied an all-zero revision digest.
    invalid_width,   ///< Zero pairs per shard.
    invalid_task     ///< Unknown, stale or misaligned requested range.
};

/// @brief Name a shards failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::missing_context:
        return "missing_context";
    case Error::invalid_width:
        return "invalid_width";
    case Error::invalid_task:
        return "invalid_task";
    }
    return "unknown";
}

/// @brief Structural errors while freezing inputs or evaluating one worker task.
using Failure = std::variant<Error, fleet::Error>;

/// @brief Verification level for worker responses.
enum class Audit {
    exhaustive, ///< Also replay every pair-slab with the exhaustive fleet kernel.
    integrity   ///< Validate identity, checksum, counts, keys, ordering and diagnostic structure.
};

/// @brief Reason for rejecting received work or requesting re-execution.
enum class Problem {
    missing,     ///< One or more consecutive shard ordinals were absent.
    duplicate,   ///< More than one response claimed this ordinal. All its responses were rejected.
    unexpected,  ///< The ordinal is outside the scheduled domain.
    stale,       ///< The snapshot digest differs from the frozen inventory.
    wrong_range, ///< The submitted limits differ from the assigned limits.
    corrupt,     ///< Checksum mismatch.
    invalid_content, ///< Invalid counters, keys, ordering, status or geometry fields.
    disagreement     ///< Exhaustive replay produced a different result.
};

/// @brief Coordinator diagnostic.
struct Issue {
    std::size_t ordinal; ///< First affected shard number.
    Problem reason;      ///< Cause of the rejection.
};

/// @brief Maximal contiguous range lacking accepted responses.
struct Gap {
    std::size_t begin_pair; ///< First pair requiring replay.
    std::size_t end_pair;   ///< Exclusive upper pair limit.
};

/// @brief Coordinator result over accepted shards, including uncovered intervals.
struct Report {
    std::size_t required{};                ///< Number of requested pair-slabs.
    index::Coverage received;              ///< Counts for accepted shards only.
    std::vector<fleet::Record> candidates; ///< Accepted non-outside rows in fleet traversal order.
    std::vector<Gap> incomplete;           ///< Pair timelines without accepted results.
    std::vector<Issue> issues;             ///< Detected anomalies ordered by shard number.
    digest::Hash
        checksum{}; ///< Digest of snapshot and reconciled contents, independent of arrival order.

    /// @brief Test whether exactly one valid response exists for every scheduled range.
    /// @return True only on full inventory reconciliation. Geometry may still be unresolved.
    [[nodiscard]] bool reconciled() const noexcept;
    /// @brief Check reconciliation and all geometric dispositions.
    /// @return True when every row is either a hit or proven outside.
    [[nodiscard]] bool classified() const noexcept;
};

/// @brief Bounded orbital inventory implemented by conjkit::orbital_shards.
class BoundedInventory;
/// @brief Preflight or execution error of a bounded orbital task.
using BoundedFailure = std::variant<Error, fleet::Error, schedule::Error>;

/// @brief Owned immutable snapshot and deterministic partition, shareable by worker threads.
class Inventory {
  public:
    /**
     * @brief Validate and copy the entire fleet plan before dispatch.
     * @param plan Input order defines pair roles. Slabs follow the common time grid in seconds.
     * @param context Nonzero digest of external dependencies, including epoch, frame and revision.
     * @param pairs_per_shard Positive maximum number of full pair timelines in one job.
     * @return Frozen inventory or a structural fault.
     */
    [[nodiscard]] static std::expected<Inventory, Failure>
    freeze(const fleet::Plan& plan, digest::Hash context, std::size_t pairs_per_shard);

    /// @brief Freeze bounded full trajectories. Include orbital_shards.hpp for the result type.
    /// @param plan Normalized orbital catalog and screening profile.
    /// @param context Nonzero revision digest including the analysis manifest.
    /// @param pairs_per_shard Positive maximum number of entire pair timelines per job.
    /// @return Immutable bounded inventory or a structural failure.
    [[nodiscard]] static std::expected<BoundedInventory, BoundedFailure>
    freeze(const orbital_fleet::Plan& plan, digest::Hash context, std::size_t pairs_per_shard);

    /// @brief Count scheduled jobs.
    /// @return Number of shards, or zero for a moved-from object.
    [[nodiscard]] std::size_t size() const noexcept;
    /// @brief Get one request without allocating an inventory-sized job list.
    /// @param ordinal Zero-based job index.
    /// @return Exact assigned work or no value for an invalid index.
    [[nodiscard]] std::optional<Task> task(std::size_t ordinal) const noexcept;
    /// @brief Evaluate all pair-slabs in one assigned range with indexed screening.
    /// @param request Task from this inventory or another identical frozen snapshot and partition.
    /// @return Complete worker response or a structural fault.
    [[nodiscard]] std::expected<Packet, Failure> execute(const Task& request) const;
    /**
     * @brief Check range ownership and worker outputs, retaining all accepted rows and gaps.
     * @param packets Responses in arbitrary completion order.
     * @param audit Verification level. Exhaustive replay is the default.
     * @return Reconciliation report. Any missing or rejected work requires follow-up.
     */
    [[nodiscard]] Report join(std::span<const Packet> packets,
                              Audit audit = Audit::exhaustive) const;

  private:
    /// @brief Implementation storage for copied source inputs and traversal metadata.
    struct Catalog;
    /// @brief Adopt owned snapshot storage.
    /// @param catalog Immutable, validated inputs.
    explicit Inventory(std::shared_ptr<const Catalog> catalog);
    std::shared_ptr<const Catalog> catalog_; ///< Shared read-only snapshot.
};
} // namespace conjkit::shards
