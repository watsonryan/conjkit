/**
 * @file manifest.hpp
 * @brief Persist immutable ground run inputs and detect stale event dependencies.
 * @author Watson
 */
#pragma once
#include <conjkit/contracts.hpp>
#include <conjkit/digest.hpp>
#include <string>
#include <string_view>
#include <vector>

/// @brief Canonical run inventories for cutoff replay and selective invalidation.
namespace conjkit::manifest {
/// @brief Required families in a complete ground run, each with an explicit artifact.
enum class Kind : std::uint8_t {
    catalog = 1,   ///< Catalog and required external objects.
    protected_set, ///< Enrolled vehicles and roles.
    ephemeris,     ///< Nominal state histories.
    maneuvers,     ///< Past actions and modeled alternatives.
    covariance,    ///< Uncertainty products and correlation assumptions.
    frames_time,   ///< Frame realizations, offsets and Earth orientation.
    radius,        ///< Combined hard-body geometry model.
    exclusions,    ///< Declared exclusions, including an explicit empty list.
    executable,    ///< Program bytes, compiler, libraries and flags.
    environment,   ///< Floating point and target configuration.
    screening,     ///< Volumes, per-role applicability and interval policy.
    reporting,     ///< Selected public reporting profile.
    methods,       ///< Numerical requests and work limits.
    policy         ///< Assessment rules, evidence requirements and deadlines.
};

/// @brief Source semantics. Geometry alone cannot establish an execution.
enum class Role : std::uint8_t {
    artifact,       ///< Generic inventory input.
    nominal,        ///< Original trajectory for this object.
    candidate,      ///< Precomputed alternative to the nominal trajectory.
    dispersion,     ///< Perturbation trial of the parent candidate.
    reconstruction, ///< Reconstructed trajectory based on an observed execution.
    measurement     ///< Measured execution in the maneuver archive.
};
/// @brief Cancellation or supersession as known to the archive.
struct Retirement {
    Instant received; ///< First trusted receipt of the notice.
    bool superseded;  ///< False for a cancellation.
    /// @brief Compare both the notice and its availability.
    friend bool operator==(const Retirement&, const Retirement&) = default;
};
/// @brief Producer assertions and archive evidence for a versioned input.
/// @details The enclosing Input supplies object, kind, raw digest, receipt and support.
/// Trust is a caller assertion. A digest does not authenticate a producer.
struct Revision {
    std::uint64_t id;          ///< Nonzero source revision, independent of the stable manifest key.
    Instant created;           ///< Source creation under the same TAI clock as the receipt.
    digest::Hash producer;     ///< Nonempty producer identity digest.
    bool trusted_receipt{};    ///< Explicit evidence for the associated first receipt.
    Role role{};               ///< Semantic use of this input.
    std::uint64_t parent{};    ///< Same-object nominal or candidate revision.
    std::uint64_t trial{};     ///< Nonzero perturbation trial for a dispersion.
    std::uint64_t execution{}; ///< ID of the measured maneuver for a reconstruction.
    std::optional<Retirement> retired{}; ///< First notice, projected to the cutoff on encoding.
    /// @brief Compare all source clocks and lineage.
    friend bool operator==(const Revision&, const Revision&) = default;
};

/// @brief One immutable version of an external artifact indexed by kind and key.
struct Input {
    Kind kind;                          ///< Role in the calculation.
    std::uint64_t key;                  ///< Nonzero stable identifier within this family.
    std::uint64_t subject;              ///< Object ID or zero for all objects.
    Instant received;                   ///< First availability, no later than the run cutoff.
    Instant from;                       ///< Inclusive beginning of applicability.
    Instant through;                    ///< Inclusive end of applicability.
    digest::Hash hash;                  ///< SHA-256 of canonical external bytes.
    std::optional<Revision> revision{}; ///< Absent only in legacy v1 inventories.
    /// @brief Compare all metadata and the artifact hash.
    /// @param a First record.
    /// @param b Second record.
    /// @return True for identical artifact records.
    friend bool operator==(const Input& a, const Input& b) = default;
};
/// @brief Complete inventory with a single receipt cutoff and exclusive expiration.
struct Run {
    Instant cutoff;            ///< TAI time of the last admissible receipt.
    Instant valid_until;       ///< First TAI instant when the run is expired.
    std::vector<Input> inputs; ///< All selected input versions.
};
/// @brief Ordered event identity with a closed encounter interval.
struct Scope {
    std::uint64_t primary;   ///< Protected vehicle.
    std::uint64_t secondary; ///< Other object.
    TcaWindow time;          ///< Inclusive affected TAI bracket.
};
/// @brief Invalid input or corrupted persistent record.
enum class Error {
    bad_record,             ///< Invalid field, scope or interval.
    missing,                ///< Missing required artifact family.
    future,                 ///< A record was received after the cutoff.
    duplicate,              ///< A kind and key pair was repeated.
    order,                  ///< The comparison reverses the time of knowledge.
    encoding,               ///< Unrecognized or noncanonical byte stream.
    checksum,               ///< The stored SHA-256 does not match the payload.
    missing_revision,       ///< No immutable source revision provided.
    missing_receipt,        ///< First receipt unknown or untrusted.
    creation_after_receipt, ///< Source creation follows the asserted receipt.
    inactive,               ///< An input was already canceled or superseded.
    invalid_lineage,        ///< Invalid parent, role, trial or measurement link.
    mismatched_product,     ///< Decoded product, producer or raw digest disagrees.
    outside_support         ///< Supplied revision does not cover the requested interval.
};

/// @brief Name a manifest failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::bad_record:
        return "bad_record";
    case Error::missing:
        return "missing";
    case Error::future:
        return "future";
    case Error::duplicate:
        return "duplicate";
    case Error::order:
        return "order";
    case Error::encoding:
        return "encoding";
    case Error::checksum:
        return "checksum";
    case Error::missing_revision:
        return "missing_revision";
    case Error::missing_receipt:
        return "missing_receipt";
    case Error::creation_after_receipt:
        return "creation_after_receipt";
    case Error::inactive:
        return "inactive";
    case Error::invalid_lineage:
        return "invalid_lineage";
    case Error::mismatched_product:
        return "mismatched_product";
    case Error::outside_support:
        return "outside_support";
    }
    return "unknown";
}
/// @brief The offending archive record, with zero IDs for an inventory-wide error.
struct Issue {
    Error reason{};           ///< Specific admissibility failure.
    Kind kind{};              ///< Source family.
    std::uint64_t subject{};  ///< Object ID or zero for a global input.
    std::uint64_t key{};      ///< Stable input key.
    std::uint64_t revision{}; ///< Affected version when known.
};
/// @brief Check every selected source at the historical cutoff.
/// @param run Complete inventory with v2 metadata. Omit future unselected revisions.
/// @return Success or the first inadmissible revision. Planning needs no reconstruction.
[[nodiscard]] std::expected<void, Issue> admit(const Run& run);
/// @brief Applicability of a previous review to this scope only.
enum class Change {
    current,          ///< Same dependencies and valid time, with no decision implied.
    expired,          ///< A review or current inventory expired.
    missing_coverage, ///< At least one required family lacks full interval coverage.
    dependencies      ///< An applicable artifact was added, changed or removed.
};
/// @brief Serialize in canonical order including version tag and checksum.
/// @details All legacy inputs yield v1. All revision records yield v2, excluding retirement
/// notices still unknown at the cutoff. Mixed inventories are invalid.
/// @param run Full inventory. The caller persists the returned bytes in binary mode.
/// @return Canonical byte string or an invalid inventory error.
[[nodiscard]] std::expected<std::string, Error> encode(const Run& run);
/// @brief Verify and reconstruct an inventory from its exact bytes.
/// @param bytes Value previously returned by encode.
/// @return Verified inventory or a structural or integrity error.
[[nodiscard]] std::expected<Run, Error> decode(std::string_view bytes);
/// @brief Check the continued relevance of earlier work at one event.
/// @param previous Snapshot actually used by the assessment.
/// @param latest New complete inventory including superseding products.
/// @param event Pair and time bracket whose inputs matter.
/// @param now Review time at or after the later cutoff.
/// @return Applicability or typed error. No value grants operational clearance.
[[nodiscard]] std::expected<Change, Error> check(const Run& previous, const Run& latest,
                                                 Scope event, Instant now);
} // namespace conjkit::manifest
