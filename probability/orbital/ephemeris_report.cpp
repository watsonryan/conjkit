/**
 * @file ephemeris_report.cpp
 * @brief Accumulate entry histories, identify passages and compare independent trial evidence.
 * @author Watson
 */
#include "ephemeris_interval.hpp"
#include "ephemeris_support.hpp"

#include <algorithm>
#include <cmath>

namespace conjkit::ephemeris_pc {
namespace {
/// @brief Build nondecreasing partial counts at the final Simpson nodes.
/// @param[in,out] report Complete segment histories.
/// @return True if all count increments are representable.
bool cumulative(Report& report) {
    double base = 0., lost = 0.;
    for (std::size_t k = 0; k < report.segments.size(); ++k) {
        const auto& history = *report.segments[k].history;
        const auto& rows = history.samples;
        if (rows.size() < 3 || rows.size() % 2 == 0) return false;
        const auto add = [&](std::size_t index, double count) {
            report.curve.push_back({k, index, count, std::min(count, 1.)});
        };
        if (!k) add(0, 0.);
        const double step = (rows.back().time_s - rows.front().time_s) / (rows.size() - 1);
        const double increment = history.evidence.nc - lost;
        const double end = base + increment;
        lost = (end - base) - increment;
        double accumulated = 0.;
        for (std::size_t i = 0; i + 2 < rows.size(); i += 2) {
            const double x = rows[i].rate.per_s, y = rows[i + 1].rate.per_s,
                         z = rows[i + 2].rate.per_s;
            const double total = (x + 4 * y + z) * (step / 3.);
            // A quadratic interpolant may dip below zero between nodes.
            // Keep the Simpson panel total and clip only the midpoint split.
            const double half = std::clamp((5 * x + 8 * y - z) * (step / 12.), 0., total);
            const double midpoint = std::min(end, base + (accumulated + half));
            accumulated += total;
            const double next = i + 3 == rows.size() ? end : std::min(end, base + accumulated);
            if (!std::isfinite(midpoint) || !std::isfinite(next)) return false;
            add(i + 1, midpoint);
            add(i + 2, next);
        }
        base = end;
    }
    return true;
}

/// @brief Partition the continuous rate history at minima between positive peaks.
/// @param[in,out] report Complete cumulative curve and segment histories.
/// @param single Caller asserts at most one entry per passage.
void passages(Report& report, bool single) {
    auto& rows = report.curve;
    const auto rate = [&](std::size_t i) {
        const auto& row = rows[i];
        return report.segments[row.segment].history->samples[row.sample].rate.per_s;
    };
    std::size_t first = 0;
    for (std::size_t i = 0; i < rows.size();) {
        std::size_t j = i;
        while (j + 1 < rows.size() && rate(j + 1) == rate(i))
            ++j;
        if (rate(i) > 0. && (!i || rate(i - 1) < rate(i)) &&
            (j + 1 == rows.size() || rate(j + 1) < rate(i))) {
            if (!report.passages.empty()) {
                auto& previous = report.passages.back();
                first = previous.peak;
                for (auto m = first + 1; m < i; ++m)
                    if (rate(m) < rate(first)) first = m;
                previous.last = first;
                previous.nc = rows[first].nc - rows[previous.first].nc;
            }
            report.passages.push_back({first, i, rows.size() - 1, rows.back().nc - rows[first].nc});
        }
        i = j + 1;
    }
    if (!single || std::any_of(report.passages.begin(), report.passages.end(),
                               [](const auto& p) { return p.nc > 1.; }))
        return;
    double largest = 0., independent = 0.;
    for (const auto& passage : report.passages) {
        for (std::size_t i = passage.first; i <= passage.last; ++i) {
            const double part = rows[i].nc - rows[passage.first].nc;
            rows[i].pc_lower = std::max(largest, part);
            rows[i].pc_independent = std::fma(1. - independent, part, independent);
        }
        largest = *rows[passage.last].pc_lower;
        independent = *rows[passage.last].pc_independent;
    }
    if (report.passages.empty())
        for (auto& row : rows) {
            row.pc_lower = 0.;
            row.pc_independent = 0.;
        }
    report.pc_lower = largest;
    report.pc_independent = independent;
}
} // namespace

std::expected<Report, Error> detail::aggregate(Report result, const Options& options) {
    double lost = 0., largest = 0.;
    result.orbital = options.orbital;
    for (auto& segment : result.segments) {
        result.remediation.merge(segment.remediation);
        result.search.lagrange += segment.search.lagrange;
        result.search.transported += segment.search.transported;
        result.search.exact += segment.search.exact;
        const auto duration =
            options.orbital ? orbit::offset(segment.end, segment.begin)
                            : static_cast<double>(elapsed(segment.begin, segment.end)) * 1.e-9;
        if (!segment.history || segment.screened) {
            result.omitted.push_back({segment.begin, 0., duration});
        } else {
            const auto& samples = segment.history->samples;
            const auto first = samples.front().time_s, last = samples.back().time_s;
            result.evaluated.push_back({segment.begin, first, last});
            if (first > 0.) result.omitted.push_back({segment.begin, 0., first, true, false});
            if (last < duration)
                result.omitted.push_back({segment.begin, last, duration, false, true});
            auto& quality = segment.history->quality;
            if (first > 0. || last < duration) quality.omitted_upper.reset();
            result.quality.underflow |= quality.underflow;
            result.quality.negative_directions += quality.negative_directions;
            result.quality.nonpositive_directions += quality.nonpositive_directions;
            result.quality.evaluations += quality.evaluations;
            result.quality.angular_delta =
                std::max(result.quality.angular_delta, quality.angular_delta);
        }
        if (segment.history) {
            const double nc = segment.history->evidence.nc;
            const double increment = nc - lost;
            const double sum = result.covered_nc + increment;
            if (!std::isfinite(sum)) return std::unexpected(Error::numerical_range);
            lost = (sum - result.covered_nc) - increment;
            result.covered_nc = sum;
            largest = std::max(largest, nc);
        } else
            ++result.unavailable;
    }
    if (!result.unavailable &&
        std::ranges::all_of(result.transitions, &trajectory::Transition::compatible)) {
        const auto evidence = rates::interpret(result.covered_nc, options.integration.probability);
        if (!evidence) return std::unexpected(Error::numerical_range);
        result.total = *evidence;
        result.quality.converged = std::ranges::all_of(result.segments, [](const Segment& cell) {
            return cell.history && cell.history->quality.converged;
        });
        if (result.omitted.empty()) result.quality.omitted_upper = 0.;
        if (options.single_entry_per_segment && largest <= 1.) result.pc_lower = largest;
        if (!cumulative(result)) return std::unexpected(Error::numerical_range);
        passages(result, options.single_entry_per_passage);
        if (options.orbital && options.orbital->diagnostics) {
            auto& diagnostic = result.interpolation.emplace();
            for (const auto& cell : result.segments) {
                const auto& d = *cell.interpolation;
                diagnostic.minimum_nc += d.minimum_nc;
                diagnostic.maximum_nc += d.maximum_nc;
                diagnostic.uncertainty = std::hypot(diagnostic.uncertainty, d.uncertainty);
            }
        }
    }
    return result;
}

std::expected<Comparison, Error> compare(const Report& report,
                                         const bfmc::Product& product) noexcept {
    const auto& s = product.scope;
    const auto counts = product.sample.counts;
    if (!report.total || report.segments.empty() || report.primary != s.primary ||
        report.secondary != s.secondary || s.start != report.segments.front().begin ||
        s.stop != report.segments.back().end || s.tca < s.start || s.tca > s.stop || !s.event ||
        !s.radius_um || static_cast<double>(s.radius_um) / 1.e6 != report.radius_m ||
        counts.trials != s.trials || !product.sample.external ||
        *product.sample.external == digest::Hash{} || s.manifest == digest::Hash{})
        return std::unexpected(Error::invalid_product);
    const auto limits = sampling::clopper_pearson(counts, product.sample.confidence);
    if (!limits) return std::unexpected(Error::invalid_product);
    return Comparison{static_cast<double>(counts.hits) / counts.trials, *limits, product};
}
} // namespace conjkit::ephemeris_pc
