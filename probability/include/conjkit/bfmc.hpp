/**
 * @file bfmc.hpp
 * @brief Check external Monte Carlo trial minima against an archive record.
 * @author Watson
 */
#pragma once

#include <conjkit/contracts.hpp>
#include <conjkit/sequence.hpp>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <string_view>

/// @brief Strict portable interchange for external Bernoulli trial minima.
namespace conjkit::bfmc {
/// @brief Exact first line of the supported unweighted study format.
inline constexpr std::string_view revision = "CONJKIT-BFMC/1";

/// @brief Predeclared encounter identity and simulation domain.
struct Scope {
    std::uint64_t primary;   ///< Nonzero ordered protected object archive ID.
    std::uint64_t secondary; ///< Distinct nonzero secondary archive ID.
    std::uint64_t event;     ///< Nonzero archive ID for this particular minimum.
    digest::Hash manifest;   ///< SHA-256 of the pinned external study definition.
    Instant start;           ///< Inclusive beginning of every trial in TAI nanoseconds.
    Instant tca;             ///< Nominal event TCA in TAI nanoseconds.
    Instant stop;            ///< Inclusive end of every trial in TAI nanoseconds.
    std::uint64_t radius_um; ///< Positive combined spherical radius in micrometers.
    std::uint64_t trials;    ///< Predeclared fixed number of independent trials.
};

/// @brief Independently pinned archive and analysis controls.
struct Request {
    Scope scope;              ///< Required encounter, manifest, time domain and fixed trial count.
    digest::Hash product;     ///< Expected SHA-256 of every supplied product byte.
    Instant received;         ///< Known local receipt time in TAI nanoseconds.
    Instant cutoff;           ///< Last admitted receipt time in TAI nanoseconds.
    double confidence;        ///< Marginal one-sided confidence strictly between zero and one.
    std::size_t max_bytes;    ///< Inclusive caller limit on product size in bytes.
    std::uint64_t max_trials; ///< Inclusive caller work limit in trials.
    std::uint64_t scenario{}; ///< Scenario independently pinned to this manifest.
    std::uint64_t primary_revision{};   ///< Authorized primary revision.
    std::uint64_t secondary_revision{}; ///< Authorized secondary revision.
};

/// @brief Prepare the exact comparison domain from a trusted sampling roster.
/// @param request Independently supplied fixed trial design and physical identity.
/// @return Expected domain, including product digest, for a strict evidence match.
[[nodiscard]] sequence::RequestedDomain requested(const Request& request) noexcept;

/// @brief Complete evidence snapshot with no borrowed views into the input.
struct Product {
    Scope scope;             ///< Verified event and manifest binding.
    Instant created;         ///< Producer creation instant in TAI nanoseconds.
    Instant received;        ///< Archive receipt instant in TAI nanoseconds.
    Instant cutoff;          ///< Applied receipt cutoff in TAI nanoseconds.
    std::size_t bytes;       ///< Size of the hashed document in bytes.
    sequence::Sample sample; ///< Verified counts, local confidence and product SHA-256.
};

/// @brief Rejection category for an external product.
enum class Error {
    request,    ///< Invalid caller identity, confidence, scope or missing digest.
    future,     ///< Archive receipt is later than the cutoff.
    limit,      ///< Byte count, fixed trial count or digest capacity exceeded.
    digest,     ///< Raw bytes do not match the independently supplied SHA-256.
    format,     ///< Invalid grammar, revision, units or integer representation.
    scope,      ///< File metadata disagrees with the pinned event or manifest.
    chronology, ///< Producer creation follows receipt.
    sequence,   ///< Missing, duplicated or out-of-order trial.
    duration,   ///< Trial did not span the requested duration in nanoseconds.
    epoch,      ///< Closest approach lies outside the closed simulation window.
    outcome,    ///< Invalid indicator or disagreement with the closed sphere test.
    trailing    ///< Extra bytes after the final trial.
};

/// @brief Name a bfmc failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::request:
        return "request";
    case Error::future:
        return "future";
    case Error::limit:
        return "limit";
    case Error::digest:
        return "digest";
    case Error::format:
        return "format";
    case Error::scope:
        return "scope";
    case Error::chronology:
        return "chronology";
    case Error::sequence:
        return "sequence";
    case Error::duration:
        return "duration";
    case Error::epoch:
        return "epoch";
    case Error::outcome:
        return "outcome";
    case Error::trailing:
        return "trailing";
    }
    return "unknown";
}

/// @brief First rejection, without partial statistical evidence.
struct Failure {
    Error code;         ///< Failure category.
    std::uint64_t line; ///< One-based line, or zero before parsing begins.
};

/**
 * @brief Check a complete external study and count each trial exactly once.
 * @param bytes Immutable original product bytes including the final LF.
 * @param request Independently supplied scope, digest, receipt, confidence and work limits.
 * @return Owned provenance with an external sequence sample or the first rejection.
 * @pre Keep the bytes and request unchanged throughout this call.
 */
[[nodiscard]] std::expected<Product, Failure> read(std::string_view bytes,
                                                   const Request& request) noexcept;
} // namespace conjkit::bfmc
