/**
 * @file sdmc_internal.hpp
 * @brief Common fixed-size Monte Carlo accounting and validation for trajectory models.
 * @author Watson
 */
#pragma once
#include <conjkit/sdmc.hpp>
#include <conjkit/errors.hpp>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <type_traits>

/// @brief Private helpers shared between the simple and numerical propagators.
namespace conjkit::sdmc::detail {
/// @brief Check common numerical controls and interval representability.
/// @param ensemble Joint state, sample count and confidence.
/// @param options Timing and accuracy settings.
/// @return Success or a plan error.
inline std::expected<void, Error> check(const orbital_sampling::Study& ensemble,
                                        const Options& options) noexcept {
    if (auto result = orbital_sampling::validate(ensemble); !result) return result;
    const auto c = (1. + ensemble.confidence) * .5;
    if (!(c > .5 && c < 1)) return std::unexpected(Error::numerical_range);
    if (!(options.time_tolerance_s > 0 && std::isfinite(options.time_tolerance_s) &&
          options.relative_target > 0 && std::isfinite(options.relative_target) && options.bins &&
          options.bins <= max_bins))
        return std::unexpected(Error::invalid_input);
    return {};
}

/// @brief Equal-tailed limits using the binomial inversion shared with other estimators.
/// @param counts Trial and success totals.
/// @param confidence Joint coverage.
/// @return Interval or an original binomial error.
inline std::expected<Interval, sampling::Error> central(sampling::Counts counts,
                                                        double confidence) noexcept {
    const auto c = (1. + confidence) * .5;
    if (!(c > .5 && c < 1)) return std::unexpected(sampling::Error::numerical_range);
    const auto bounds = sampling::clopper_pearson(counts, c);
    if (!bounds) return error_of(bounds);
    return Interval{bounds->lower, bounds->upper, confidence};
}

/// @brief Check both ends of the confidence interval against a positive target.
/// @param bounds Equal-tailed interval.
/// @param p Anticipated or observed fraction.
/// @param target Allowed fractional deviation.
/// @return True if the precision requirement is met.
inline bool achieved(Interval bounds, double p, double target) noexcept {
    return p > 0 && std::max(p - bounds.lower, bounds.upper - p) <= target * p;
}

/// @brief Map a contact time to a left-closed interval with the last endpoint included.
/// @param w Complete observation window.
/// @param bins Number of equal-duration intervals.
/// @param t Event time within the window.
/// @return Zero-based bin index.
inline unsigned bin(const Window& w, unsigned bins, double t) noexcept {
    if (bins == 1 || w.begin_s == w.end_s) return 0;
    const double fraction = (t - w.begin_s) / (w.end_s - w.begin_s);
    return std::min(bins - 1, static_cast<unsigned>(fraction * bins));
}

/// @brief Update timing extrema of the first contacts.
/// @param totals Diagnostics receiving a new range.
/// @param earliest First contact minimum in seconds.
/// @param latest First contact maximum in seconds.
inline void extend(Statistics& totals, double earliest, double latest) noexcept {
    if (!totals.earliest_s || earliest < *totals.earliest_s) totals.earliest_s = earliest;
    if (!totals.latest_s || latest > *totals.latest_s) totals.latest_s = latest;
}

/// @brief Register an initial overlap or new entry during chronological processing.
/// @param trial Single-trial result.
/// @param stats Optional destination for aggregate timing bins.
/// @param window Entire observation window.
/// @param bins Histogram resolution.
/// @param t Contact time.
inline void record(Trial& trial, Statistics* stats, const Window& window, unsigned bins,
                   double t) noexcept {
    const bool first = !trial.entry_s;
    if (first) trial.entry_s = t;
    ++trial.contacts;
    if (stats) {
        const auto i = bin(window, bins, t);
        ++stats->all[i];
        ++stats->contacts;
        if (first) {
            ++stats->first[i];
            extend(*stats, t, t);
        }
    }
}

/// @brief Evaluate a worker range without retaining a potentially large sample buffer.
/// @tparam Plan Input model.
/// @tparam Compute Trial evaluator.
/// @param study Frozen plan.
/// @param first Global trial index.
/// @param count Contiguous trial count.
/// @param limit Work ceiling for a shard or a whole local study.
/// @param compute Function taking the global index and optional histogram sink.
/// @return Complete worker result or first failure.
template <class Plan, class Compute>
std::expected<Partition<Plan>, Failure> execute(const Plan& study, std::uint64_t first,
                                                std::uint64_t count, std::uint64_t limit,
                                                Compute compute) noexcept {
    if (count > limit) return std::unexpected(Failure{Error::work_limit, {}});
    if (!count || first >= study.ensemble.trials || count > study.ensemble.trials - first)
        return std::unexpected(Failure{Error::invalid_input, {}});
    Partition<Plan> out{study, first, {count, 0}};
    const auto& w = study.ensemble.window;
    for (auto i = first; i < first + count; ++i) {
        auto value = compute(i, &out.statistics);
        if (!value) return std::unexpected(Failure{value.error(), i});
        out.counts.hits += value->entry_s.has_value();
        out.statistics.initial_overlaps += value->initial_overlap;
        out.statistics.boundary_minima +=
            (value->closest_s == w.begin_s || value->closest_s == w.end_s);
        out.statistics.accepted += value->accepted;
        out.statistics.rejected += value->rejected;
    }
    return out;
}

/// @brief Validate summary consistency before adding a single worker to a study.
/// @tparam Plan Input model.
/// @param part Worker result.
/// @return True for consistent time ranges and integer diagnostics.
template <class Plan> bool consistent(const Partition<Plan>& part) noexcept {
    const auto& s = part.statistics;
    const auto [n, hits] = part.counts;
    const auto& w = part.study.ensemble.window;
    const auto bins = part.study.options.bins;
    if (!n || n > sampling::max_shard_trials || hits > n || s.initial_overlaps > hits ||
        s.boundary_minima > n || s.contacts > n * (w.max_intervals + 1) ||
        s.initial_overlaps > s.first[0] || s.earliest_s.has_value() != (hits > 0) ||
        s.latest_s.has_value() != (hits > 0))
        return false;
    std::uint64_t first = 0, all = 0;
    for (unsigned i = 0; i < max_bins; ++i) {
        if (s.first[i] > hits || s.first[i] > s.all[i] || s.all[i] > s.contacts ||
            (i >= bins && s.all[i]))
            return false;
        first += s.first[i];
        all += s.all[i];
    }
    if (first != hits || all != s.contacts || (!hits && all)) return false;
    if (hits) {
        const double a = *s.earliest_s, b = *s.latest_s;
        if (!(a >= w.begin_s && a <= b && b <= w.end_s) || (s.initial_overlaps && a != w.begin_s))
            return false;
        const auto lo = bin(w, bins, a), hi = bin(w, bins, b);
        if (!s.first[lo] || !s.first[hi]) return false;
        for (unsigned i = 0; i < bins; ++i)
            if ((i < lo || i > hi) && s.first[i]) return false;
    }
    return true;
}

/// @brief Record angular sampling, position-only and common random-coordinate usage.
/// @tparam Plan Frozen model type.
/// @param result Complete sample counts.
/// @return Flags separate from numerical convergence.
template <class Plan> Usage usage(const Partition<Plan>& result) noexcept {
    Usage flags{};
    if constexpr (std::is_same_v<Plan, Study>) {
        flags.fixed_velocity = result.study.dynamics == Dynamics::position_only;
        flags.equinoctial =
            result.study.elements[0].has_value() || result.study.elements[1].has_value();
    }
    for (unsigned col = 0; col < 12; ++col) {
        bool primary = false, secondary = false;
        for (unsigned row = 0; row < (flags.fixed_velocity ? 3u : 6u); ++row) {
            primary |= result.study.ensemble.factor[row][col] != 0;
            secondary |= result.study.ensemble.factor[row + 6][col] != 0;
        }
        flags.shared_noise |= primary && secondary;
    }
    flags.window_boundary = result.statistics.initial_overlaps || result.statistics.boundary_minima;
    flags.zero_hits = !result.counts.hits;
    return flags;
}

/// @brief Produce marginal limits, joint limits and the observed precision flag.
/// @tparam Plan Input model.
/// @param result Complete local or merged study.
/// @return Complete estimate or a failure retaining the binomial cause.
template <class Plan>
std::expected<Estimate, Failure> summarize(const Partition<Plan>& result) noexcept {
    const auto c = result.study.ensemble.confidence;
    const auto report = sampling::fixed(result.counts, c, result.study.options.relative_target);
    if (!report) return std::unexpected(Failure{report.error(), {}});
    return Estimate{result.counts,
                    report->fraction,
                    report->marginal,
                    {report->central.lower, report->central.upper, c},
                    report->precision == sampling::Precision::met,
                    result.statistics,
                    usage(result)};
}

/// @brief Enforce plan identity and complete ordered coverage before computing limits.
/// @tparam Plan Input model.
/// @tparam Compatible Model-specific check on the worker's plan and numerical step totals.
/// @param study Expected plan.
/// @param shards Sorted worker results.
/// @param compatible Additional compatibility test.
/// @return Estimate or an explicit failure.
template <class Plan, class Compatible>
std::expected<Estimate, Failure> reduce(const Plan& study, std::span<const Partition<Plan>> shards,
                                        Compatible compatible) noexcept {
    Partition<Plan> total{study, 0};
    auto& dest = total.statistics;
    for (const auto& part : shards) {
        if (!orbital_sampling::same(study.ensemble, part.study.ensemble) ||
            study.options != part.study.options || !compatible(part))
            return std::unexpected(Failure{Error::mixed_study, {}});
        if (part.first != total.counts.trials ||
            part.counts.trials > study.ensemble.trials - total.counts.trials || !consistent(part))
            return std::unexpected(Failure{Error::incomplete, {}});
        const auto& src = part.statistics;
        total.counts.trials += part.counts.trials;
        total.counts.hits += part.counts.hits;
        dest.initial_overlaps += src.initial_overlaps;
        dest.contacts += src.contacts;
        dest.boundary_minima += src.boundary_minima;
        dest.accepted += src.accepted;
        dest.rejected += src.rejected;
        if (src.earliest_s) extend(dest, *src.earliest_s, *src.latest_s);
        for (unsigned i = 0; i < study.options.bins; ++i) {
            dest.first[i] += src.first[i];
            dest.all[i] += src.all[i];
        }
    }
    if (total.counts.trials != study.ensemble.trials)
        return std::unexpected(Failure{Error::incomplete, {}});
    return summarize(total);
}
} // namespace conjkit::sdmc::detail
