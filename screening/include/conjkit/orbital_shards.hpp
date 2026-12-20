/**
 * @file orbital_shards.hpp
 * @brief Distribute complete orbital pair timelines and verify the returned geometry.
 * @author Watson
 */
#pragma once

#include <conjkit/orbital_fleet.hpp>
#include <conjkit/shards.hpp>

namespace conjkit::shards {
/// @brief Complete timelines for one contiguous ordinal range.
struct BoundedPacket {
    Task task;                  ///< Frozen context, work identity and pair ordinal range.
    orbital_fleet::Study study; ///< Full coverage, diagnostics and exclusion certificates.
    digest::Hash checksum{};    ///< Canonical fingerprint of all preceding fields.
};

/// @brief Compute a checksum over the worker response, including geometry.
/// @param packet Bounded worker response.
/// @return Versioned digest. Verify the sender and completeness separately.
[[nodiscard]] digest::Hash fingerprint(const BoundedPacket& packet) noexcept;

/// @brief Serialize the exact versioned bytes covered by fingerprint without the checksum.
/// @param packet Worker response to preserve or compare byte for byte.
/// @return Canonical binary payload. No structural or geometric validation is implied.
[[nodiscard]] std::string canonical(const BoundedPacket& packet);

/// @brief Accepted timelines and pair ranges that still require a response.
struct BoundedReport {
    digest::Hash context{};        ///< Caller-supplied manifest or external dependency identity.
    digest::Hash snapshot{};       ///< Bound context, task partition and geometric request.
    std::size_t required{};        ///< Full requested count of pair-slabs.
    orbital_fleet::Study study;    ///< Accepted work in ordinal order, including unknown cells.
    std::vector<Gap> incomplete;   ///< Unaccepted full pair ranges.
    std::vector<Issue> issues;     ///< Discrepancies ordered by shard.
    Audit audit{Audit::integrity}; ///< Actual coordinator verification level.
    digest::Hash checksum{};       ///< Canonical snapshot, coverage and result digest.

    /// @return True for exactly one accepted response per required range.
    [[nodiscard]] bool reconciled() const noexcept;
    /// @return True for reconciled work with definite any-time contact classifications.
    [[nodiscard]] bool classified() const noexcept;
    /// @return True for classified, localized geometry with successful exhaustive replay.
    [[nodiscard]] bool qualified() const noexcept;
};

/// @brief Compute a versioned digest of all pair timelines, excluding dispatch details.
/// @param study Direct or partitioned bounded screen.
/// @return Content identity independent of worker completion order or partition width.
[[nodiscard]] digest::Hash study_identity(const orbital_fleet::Study& study) noexcept;

/// @brief Compare an exhaustively replayed worker report with an independent stored screen.
/// @param report Coordinator report.
/// @param context Expected external dependency digest used for dispatch.
/// @param study Geometric screen to verify.
/// @return True for exact agreement including all cells and coverage.
[[nodiscard]] bool matches(const BoundedReport& report, digest::Hash context,
                           const orbital_fleet::Study& study) noexcept;

/// @brief Owned bounded inputs and work partition. Construct via Inventory::freeze.
class BoundedInventory {
  public:
    /// @return Number of complete pair-range jobs, zero after move.
    [[nodiscard]] std::size_t size() const noexcept;
    /// @brief Resolve one assigned range.
    /// @param ordinal Zero-based job number.
    /// @return Exact request, or no value for an invalid ordinal.
    [[nodiscard]] std::optional<Task> task(std::size_t ordinal) const noexcept;
    /// @brief Execute one task against the immutable stored plan.
    /// @param request Complete job identity and range.
    /// @return All indexed pair timelines or a request or execution error.
    [[nodiscard]] std::expected<BoundedPacket, BoundedFailure> execute(const Task& request) const;
    /// @brief Reconcile packets in any arrival order and retain each omitted or rejected range.
    /// @param packets Worker results to evaluate.
    /// @param audit Verification level. Exhaustive replay is required for qualification.
    /// @return Deterministic geometry and discrepancy report.
    [[nodiscard]] BoundedReport join(std::span<const BoundedPacket> packets,
                                     Audit audit = Audit::exhaustive) const;

  private:
    friend class Inventory;
    /// @brief Independent, owned inventory data.
    struct Catalog;
    /// @brief Adopt frozen source and profile data.
    /// @param catalog Verified and owned immutable snapshot.
    explicit BoundedInventory(std::shared_ptr<const Catalog> catalog);
    std::shared_ptr<const Catalog> catalog_; ///< Immutable state shared across worker handles.
};
} // namespace conjkit::shards
