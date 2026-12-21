/**
 * @file sampling.hpp
 * @brief Host study of fixed-size Gaussian disk sampling and binomial limits.
 * @author Watson
 */
#pragma once

#include <conjkit/plane.hpp>

#include <array>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string_view>

/** @brief Reproducible projected Gaussian studies with predeclared sample counts. */
namespace conjkit::sampling {

/// Maximum trial count per study or binomial calculation.
inline constexpr std::uint64_t max_trials = (1ULL << 35) - 1;
/// Maximum work per disk sampling call.
inline constexpr std::uint64_t max_shard_trials = 1'000'000;

/// @brief Two standard normal coordinates from Philox4x32-10 and the Box-Muller transform.
/// @param seed Study key.
/// @param trial Zero-based global trial number.
/// @param lane Pair index within the trial. Lane zero reproduces the planar sampler.
/// @return Coordinates shared by all consumers of the same counter.
[[nodiscard]] std::array<double, 2> normal_pair(std::uint64_t seed, std::uint64_t trial,
                                                std::uint32_t lane) noexcept;

/** @brief Reason a sample, count or limit could not be computed. */
enum class Error : std::uint8_t {
    invalid_input,   ///< Invalid parameter, probability, count or range.
    work_limit,      ///< Trial, summation or inversion budget exceeded.
    covariance,      ///< Covariance invalid or too ill-conditioned for this method.
    numerical_range, ///< A positive quantity or a displacement is unrepresentable.
    mixed_study,     ///< Shards belong to different plans.
    incomplete       ///< The required index sequence has a gap, repeat or overlap.
};

/// @brief Name a sampling fault for a diagnostic or report.
/// @param error Fault returned by a sampling calculation.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    constexpr std::array<std::string_view, 6> names{"invalid_input",   "work_limit",  "covariance",
                                                    "numerical_range", "mixed_study", "incomplete"};
    const auto index = static_cast<std::size_t>(error);
    return index < names.size() ? names[index] : std::string_view{"unknown"};
}

/** @brief Number of Bernoulli observations and successes. */
struct Counts {
    std::uint64_t trials; ///< Fixed number of independent trials.
    std::uint64_t hits;   ///< Observed hits among those trials.
};

/**
 * @brief Two separate one-sided Clopper-Pearson limits.
 * @note Confidence is marginal for each endpoint. It is not the joint coverage.
 */
struct Limits {
    double lower;      ///< One-sided lower confidence limit.
    double upper;      ///< One-sided upper confidence limit.
    double confidence; ///< Requested confidence for each one-sided procedure.
};

/// @brief Relative accuracy verdict, separate from model applicability.
enum class Precision {
    unavailable, ///< No usable confidence calculation.
    unspecified, ///< No relative accuracy policy declared.
    inadequate,  ///< Zero hits or excessive endpoint deviations.
    met          ///< Both central endpoints met the predeclared target.
};
/// @brief Fixed-size, independent Bernoulli evidence at the requested joint confidence.
struct Fixed {
    Counts counts;   ///< Trial and hit counts supplied by the caller.
    double fraction; ///< Empirical probability including zero.
    Limits marginal; ///< Separate one-sided limits at the requested confidence.
    Limits central;  ///< Central endpoints. Each endpoint has marginal confidence (1+c)/2.
    std::optional<double> target; ///< Predeclared maximum fractional deviation.
    Precision precision;          ///< Result of the relative precision test.
};
/// @brief Evaluate complete counts once under the fixed-size independent sampling model.
/// @param counts Trial and hit totals after complete partition checks.
/// @param confidence Requested confidence for each marginal limit and the central interval.
/// @param target Optional positive maximum endpoint deviation relative to the fraction.
/// @return Statistical report or count, control or inversion failure.
/// @note Inapplicable to weighted trials, optional stopping and repeated sequential looks.
[[nodiscard]] std::expected<Fixed, Error> fixed(Counts counts, double confidence,
                                                std::optional<double> target = {}) noexcept;

/**
 * @brief Invert exact binomial tails for a fixed sample size.
 * @param counts Total trials and hits, with trials in [1, max_trials].
 * @param confidence Normal binary64 confidence strictly between zero and one.
 * @return Separate one-sided limits or a typed input or evaluation failure.
 * @note Requires independent Bernoulli trials with one common success probability.
 */
[[nodiscard]] std::expected<Limits, Error> clopper_pearson(Counts counts,
                                                           double confidence) noexcept;

/**
 * @brief Find the least trial count whose zero-hit upper limit is at most the target.
 * @param target Positive probability no greater than one.
 * @param confidence Normal binary64 confidence strictly between zero and one.
 * @return Fixed trial count or a failure when the request exceeds the budget.
 */
[[nodiscard]] std::expected<std::uint64_t, Error> zero_hit_trials(double target,
                                                                  double confidence) noexcept;

/** @brief Fixed inputs shared by the workers in one study. */
struct Study {
    pc::Plane plane;      ///< Mean in meters and covariance in square meters.
    double radius_m;      ///< Positive disk radius in meters.
    std::uint64_t seed;   ///< Philox key shared by all shards of the same study.
    std::uint64_t trials; ///< Total predeclared trial count in [1, max_trials].
};

/** @brief A result for a consecutive range of global trial indices. */
struct Shard {
    Study study;         ///< Parameters used by the worker.
    std::uint64_t first; ///< Zero-based first trial index.
    std::uint64_t count; ///< Number of trials in the range.
    std::uint64_t hits;  ///< Number of points inside or on the disk.
};

/**
 * @brief Estimate disk hits over a specified range of projected Gaussian trials.
 * @param study Fixed plane distribution, disk radius, seed and trial count.
 * @param first First global trial in this shard, starting at zero.
 * @param count Consecutive trials to process, from one through max_shard_trials.
 * @return Shard with exact integer hit count for that range, or a validation failure.
 * @note This is a host diagnostic. It uses no orbit propagation or adaptive stopping.
 */
[[nodiscard]] std::expected<Shard, Error> disk(const Study& study, std::uint64_t first,
                                               std::uint64_t count) noexcept;

/**
 * @brief Verify the plan and exact coverage before summing independent shards.
 * @param study Fixed plan for all shards.
 * @param shards Results sorted by first trial index.
 * @return Full counts or a failure on a gap, duplicate, incompatible plan or invalid range.
 */
[[nodiscard]] std::expected<Counts, Error> aggregate(const Study& study,
                                                     std::span<const Shard> shards) noexcept;

} // namespace conjkit::sampling
