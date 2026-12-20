/**
 * @file sampling.cpp
 * @brief Invert binomial tails and count deterministic Gaussian disk samples.
 * @author Watson
 */
#include <conjkit/sampling.hpp>
#include "../../core/encounter_arithmetic.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace conjkit::sampling {
namespace {

static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits == 53);

/// Limit on successive probability ratios in either direction from the binomial mode.
constexpr unsigned max_terms = 2'000'000;

/**
 * @brief Compare one exact binomial tail with its requested probability.
 *
 * Give the modal count a power-of-two weight. Apply successive probability ratios
 * toward each endpoint. Each direction has nonincreasing ratios, so a geometric
 * series bounds the remaining weight in exact arithmetic.
 *
 * @param n Fixed number of trials.
 * @param cut First count belonging to the right tail.
 * @param p Proposed Bernoulli probability strictly between zero and one.
 * @param right Select X >= cut when true, X < cut otherwise.
 * @param target Desired probability, at most one half.
 * @param lower Select the lower endpoint when resolving ambiguous comparisons.
 * @return True to advance the low bracket, or failure on a work limit.
 */
std::expected<bool, Error> below_root(std::uint64_t n, std::uint64_t cut, double p, bool right,
                                      double target, bool lower) noexcept {
    using encounter::detail::Wide;
    // Every trial index is exactly representable. Preserve the residual in 1-p and
    // in every probability ratio. Errors in ratios compound before summation.
    const Wide probability{p}, q = Wide{1} - probability;
    const auto mode = std::min(n, static_cast<std::uint64_t>(static_cast<double>(n + 1) * p));
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    // With target as small as 2^-1022 the difference between adjacent
    // tails can be subnormal at unit scale. Shift every weight equally.
    // At most 2^35 modal weights sum to 2^291, well within binary64.
    constexpr double modal_weight = 0x1p256;
    const double tolerance = (target * modal_weight) * epsilon * epsilon;
    Wide left_tail, right_tail;
    (mode < cut ? left_tail : right_tail) = modal_weight;
    unsigned steps = 0;
    for (const bool rising : {false, true}) {
        std::uint64_t i = mode;
        Wide weight{modal_weight};
        unsigned terms = 0;
        while (rising ? i < n : i > 0) {
            if (++terms > max_terms) return std::unexpected(Error::work_limit);
            ++steps;
            const double successes = static_cast<double>(i);
            const double failures = static_cast<double>(n - i);
            const auto ratio = rising ? (failures * probability) / ((successes + 1) * q)
                                      : (successes * q) / ((failures + 1) * probability);
            weight = weight * ratio;
            if (weight.hi == 0 || (ratio.hi < 1 && weight.hi < tolerance * (1 - ratio.hi))) break;
            i = rising ? i + 1 : i - 1;
            auto& sum = i < cut ? left_tail : right_tail;
            sum = sum + weight;
        }
    }
    const auto goal = target * (left_tail + right_tail);
    const auto error = (right ? right_tail : left_tail) - goal;
    // A tiny higher-order term can place a root just beyond what looks
    // like an exact tie. Allow for accumulated second-order roundoff in
    // the ratio, weight and sum. Resolve ambiguity toward the outside.
    const double uncertainty = (steps + 1) * 16 * epsilon * epsilon * goal.hi;
    if (std::abs(error.hi) <= uncertainty) return !lower;
    return right ? error.hi < 0 : error.hi > 0;
}

/**
 * @brief Locate a one-sided endpoint in the ordered positive binary64 encodings.
 * @param counts Total observations and successes with an interior hit count.
 * @param confidence Requested one-sided confidence.
 * @param lower Select the lower endpoint when true.
 * @return Adjacent representable bracket endpoint or explicit evaluation failure.
 */
std::expected<double, Error> invert(Counts counts, double confidence, bool lower) noexcept {
    // Solve against the smaller tail directly to keep tiny probabilities visible.
    const double target = std::min(confidence, 1 - confidence);
    const bool right = lower == (confidence >= 0.5);
    const auto cut = lower ? counts.hits : counts.hits + 1;
    std::uint64_t lo = 0, hi = std::bit_cast<std::uint64_t>(1.);
    while (hi - lo > 1) {
        const auto mid = std::midpoint(lo, hi);
        const auto below =
            below_root(counts.trials, cut, std::bit_cast<double>(mid), right, target, lower);
        if (!below) return std::unexpected(below.error());
        if (*below)
            lo = mid;
        else
            hi = mid;
    }
    return std::bit_cast<double>(lower ? lo : hi);
}

/**
 * @brief Compare the exact boundary tail with the confidence requirement.
 *
 * The zero-hit condition is (1-p)^n <= 1-c and the all-hit condition is
 * p^n <= 1-c. Preserve the complement residual and use repeated squaring.
 * For small c, accumulate the complementary probability directly using the
 * probability of a union of independent events, a + b - ab.
 * @param n Positive trial count.
 * @param confidence Requested marginal confidence.
 * @param p Candidate binary64 probability.
 * @param all_hits Compare the lower endpoint for n hits instead of the upper for zero hits.
 * @return True on the conservative side, including exact equality.
 */
bool boundary_covered(std::uint64_t n, double confidence, double p, bool all_hits) noexcept {
    using encounter::detail::Wide;
    const bool complement = confidence < .5;
    Wide factor = all_hits != complement ? Wide{p} : Wide{1} - p;
    // For n > 1 the union is strictly smaller than n times a positive
    // probability. The quadratic correction can fall below the exponent range.
    if (complement && n > 1 && (factor * static_cast<double>(n) - confidence).hi <= 0) return false;
    Wide value{complement ? 0. : 1.};
    while (n) {
        if (n & 1) value = complement ? value + factor - value * factor : value * factor;
        n >>= 1;
        if (n) factor = complement ? factor + factor - factor * factor : factor * factor;
    }
    return complement ? (value - confidence).hi >= 0 : (value - (Wide{1} - confidence)).hi <= 0;
}

/**
 * @brief Bracket a boundary endpoint directly in the ordered binary64 encodings.
 * @param n Positive fixed sample size.
 * @param confidence Requested one-sided confidence.
 * @param all_hits Select the all-hit lower endpoint, otherwise the zero-hit upper endpoint.
 * @return Outward endpoint without relying on rounding behavior of log, exp or subtraction.
 */
double boundary_limit(std::uint64_t n, double confidence, bool all_hits) noexcept {
    std::uint64_t lo = 0, hi = std::bit_cast<std::uint64_t>(1.);
    while (hi - lo > 1) {
        const auto mid = std::midpoint(lo, hi);
        if (boundary_covered(n, confidence, std::bit_cast<double>(mid), all_hits) == all_hits)
            lo = mid;
        else
            hi = mid;
    }
    return std::bit_cast<double>(all_hits ? lo : hi);
}

/**
 * @brief Produce the four Philox4x32-10 words for one trial.
 * @param seed 64-bit study key.
 * @param trial Global zero-based trial index.
 * @param lane Coordinate pair within a trial.
 * @return Counter output in word order. Key addition wraps modulo 2^32.
 */
constexpr std::array<std::uint32_t, 4> block(std::uint64_t seed, std::uint64_t trial,
                                             std::uint32_t lane) noexcept {
    using Word = std::uint32_t;
    auto k0 = static_cast<Word>(seed);
    auto k1 = static_cast<Word>(seed >> 32);
    std::array<Word, 4> x{static_cast<Word>(trial), static_cast<Word>(trial >> 32), lane, 0};
    for (unsigned round = 0; round < 10; ++round) {
        const std::uint64_t a = 0xd2511f53ULL * x[0];
        const std::uint64_t b = 0xcd9e8d57ULL * x[2];
        x = {static_cast<Word>(b >> 32) ^ x[1] ^ k0, static_cast<Word>(b),
             static_cast<Word>(a >> 32) ^ x[3] ^ k1, static_cast<Word>(a)};
        k0 += 0x9e3779b9U;
        k1 += 0xbb67ae85U;
    }
    return x;
}

static_assert(block(0, 0, 0) == std::array{0x6627e8d5U, 0xe169c58dU, 0xbc57ac4cU, 0x9b00dbd8U});

/**
 * @brief Map two words to the midpoint of one of 2^52 equal bins on (0,1).
 * @param high More significant word.
 * @param low Less significant word.
 * @return An exactly representable binary64 number strictly between zero and one.
 */
double uniform(std::uint32_t high, std::uint32_t low) noexcept {
    const std::uint64_t pair = (std::uint64_t{high} << 32) | low;
    return (static_cast<double>(pair >> 12) + 0.5) * 0x1p-52;
}

/** @brief Lower triangular map from two independent standard normals into the plane. */
struct Factor {
    double xx; ///< First marginal standard deviation in meters.
    double yx; ///< Shared first normal loading in meters.
    double yy; ///< Independent second normal loading in meters.
};

/**
 * @brief Validate a study and compute the Cholesky transform in scaled coordinates.
 * @param study Common plan for all workers.
 * @return Positive diagonal factor or a typed failure without covariance clipping.
 */
std::expected<Factor, Error> prepare(const Study& study) noexcept {
    const auto& p = study.plane;
    if (study.trials > max_trials) return std::unexpected(Error::work_limit);
    if (!study.trials || !(study.radius_m > 0) || !std::isfinite(study.radius_m) ||
        !std::isfinite(p.mean_m[0]) || !std::isfinite(p.mean_m[1]) || !std::isfinite(p.xx_m2) ||
        !std::isfinite(p.xy_m2) || !std::isfinite(p.yy_m2))
        return std::unexpected(Error::invalid_input);
    const auto largest = std::max(p.xx_m2, p.yy_m2);
    if (p.xx_m2 <= 0 || p.yy_m2 <= 0 || std::abs(p.xy_m2) > largest)
        return std::unexpected(Error::covariance);
    const double scale = std::scalbn(1., std::ilogb(largest));
    const double x = p.xx_m2 / scale, y = p.yy_m2 / scale, b = p.xy_m2 / scale;
    const double bb = b * b;
    const double det = std::fma(x, y, -bb) + std::fma(-b, b, bb);
    const double major = (x + y + std::hypot(x - y, 2 * b)) / 2;
    if (det <= 1e-10 * major * major) return std::unexpected(Error::covariance);
    const double root = std::sqrt(scale);
    const Factor factor{root * std::sqrt(x), root * b / std::sqrt(x), root * std::sqrt(det / x)};
    if (p.mean_m[0] + factor.xx == p.mean_m[0] || p.mean_m[1] + factor.yy == p.mean_m[1])
        return std::unexpected(Error::numerical_range);
    return factor;
}

/**
 * @brief Check a half-open trial range before computing its end index.
 * @param n Total number of trials.
 * @param first Global start index.
 * @param count Number of requested trials.
 * @return True for nonempty ranges within the study and per-call limits.
 */
bool valid_range(std::uint64_t n, std::uint64_t first, std::uint64_t count) noexcept {
    return first < n && count > 0 && count <= max_shard_trials && count <= n - first;
}

/**
 * @brief Compare all quantities that identify a study.
 * @param a Plan requested by the caller.
 * @param b Plan reported by a worker.
 * @return True when the geometry, key and trial count agree.
 */
bool same_study(const Study& a, const Study& b) noexcept {
    return a.trials == b.trials && a.seed == b.seed && a.radius_m == b.radius_m &&
           a.plane.mean_m == b.plane.mean_m && a.plane.xx_m2 == b.plane.xx_m2 &&
           a.plane.xy_m2 == b.plane.xy_m2 && a.plane.yy_m2 == b.plane.yy_m2;
}

} // namespace

/** @brief Use closed forms for zero and all hits and invert interior binomial tails. */
std::expected<Limits, Error> clopper_pearson(Counts counts, double confidence) noexcept {
    const auto [n, hits] = counts;
    if (!n || hits > n || !(confidence > 0 && confidence < 1))
        return std::unexpected(Error::invalid_input);
    if (!std::isnormal(confidence)) return std::unexpected(Error::numerical_range);
    if (n > max_trials) return std::unexpected(Error::work_limit);
    if (hits == 0) return Limits{0., boundary_limit(n, confidence, false), confidence};
    if (hits == n) return Limits{boundary_limit(n, confidence, true), 1., confidence};
    const auto lo = invert(counts, confidence, true);
    if (!lo) return std::unexpected(lo.error());
    const auto hi = invert(counts, confidence, false);
    if (!hi) return std::unexpected(hi.error());
    return Limits{*lo, *hi, confidence};
}

std::expected<Fixed, Error> fixed(Counts counts, double confidence,
                                  std::optional<double> target) noexcept {
    if (target && !(*target > 0 && std::isfinite(*target)))
        return std::unexpected(Error::invalid_input);
    const auto limits = clopper_pearson(counts, confidence);
    if (!limits) return std::unexpected(limits.error());
    const double tail = .5 * (1. + confidence);
    if (!(tail > .5 && tail < 1.)) return std::unexpected(Error::numerical_range);
    const auto central = clopper_pearson(counts, tail);
    if (!central) return std::unexpected(central.error());
    const double fraction = static_cast<double>(counts.hits) / counts.trials;
    auto precision = Precision::unspecified;
    if (target) {
        const double error = std::max(fraction - central->lower, central->upper - fraction);
        precision =
            counts.hits && error <= *target * fraction ? Precision::met : Precision::inadequate;
    }
    return Fixed{counts, fraction, *limits, *central, target, precision};
}

/** @brief Search integer trial counts with the same upper-limit evaluation used for reporting. */
std::expected<std::uint64_t, Error> zero_hit_trials(double target, double confidence) noexcept {
    if (!(target > 0 && target <= 1 && confidence > 0 && confidence < 1))
        return std::unexpected(Error::invalid_input);
    if (!std::isnormal(confidence)) return std::unexpected(Error::numerical_range);
    std::uint64_t lo = 1, hi = max_trials;
    if (!boundary_covered(hi, confidence, target, false)) return std::unexpected(Error::work_limit);
    while (lo < hi) {
        const auto mid = std::midpoint(lo, hi);
        if (boundary_covered(mid, confidence, target, false))
            hi = mid;
        else
            lo = mid + 1;
    }
    return lo;
}

std::array<double, 2> normal_pair(std::uint64_t seed, std::uint64_t trial,
                                  std::uint32_t lane) noexcept {
    const auto words = block(seed, trial, lane);
    const double length = std::sqrt(-2 * std::log(uniform(words[0], words[1])));
    const double angle = 2 * std::numbers::pi * uniform(words[2], words[3]);
    return {length * std::cos(angle), length * std::sin(angle)};
}

/** @brief Draw one Box-Muller pair per trial, then test the transformed point against the disk. */
std::expected<Shard, Error> disk(const Study& study, std::uint64_t first,
                                 std::uint64_t count) noexcept {
    const auto factor = prepare(study);
    if (!factor) return std::unexpected(factor.error());
    if (count > max_shard_trials) return std::unexpected(Error::work_limit);
    if (!valid_range(study.trials, first, count)) return std::unexpected(Error::invalid_input);
    Shard shard{study, first, count, 0};
    for (std::uint64_t i = first; i < first + count; ++i) {
        const auto [a, b] = normal_pair(study.seed, i, 0);
        const double x = study.plane.mean_m[0] + factor->xx * a;
        const double y = study.plane.mean_m[1] + factor->yx * a + factor->yy * b;
        if (std::hypot(x, y) <= study.radius_m) ++shard.hits;
    }
    return shard;
}

/** @brief Sum adjacent ranges while enforcing the plan and fixed trial budget. */
std::expected<Counts, Error> aggregate(const Study& study, std::span<const Shard> shards) noexcept {
    if (auto plan = prepare(study); !plan) return std::unexpected(plan.error());
    Counts total{0, 0};
    for (const auto& part : shards) {
        if (!same_study(study, part.study)) return std::unexpected(Error::mixed_study);
        if (!valid_range(study.trials, part.first, part.count) || part.hits > part.count)
            return std::unexpected(Error::invalid_input);
        if (part.first != total.trials) return std::unexpected(Error::incomplete);
        total.trials += part.count;
        total.hits += part.hits;
    }
    if (total.trials != study.trials) return std::unexpected(Error::incomplete);
    return total;
}

} // namespace conjkit::sampling
