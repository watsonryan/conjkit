/**
 * @file rates_time.cpp
 * @brief Refine time histories, locate rate maxima and bound counts over supported intervals.
 * @author Watson
 */
#include "rates_field.hpp"
#include <conjkit/errors.hpp>
#include "rates_math.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

namespace conjkit::rates {
namespace {
/// @brief Local evaluation state shared by mesh refinement and peak searches.
struct Study {
    const Path& path;   ///< Supply deterministic states in the requested time window.
    double radius;      ///< Combined radius in meters.
    Options options;    ///< Numerical and work limits.
    Work& work;         ///< Charged time and angular evaluations, retained on failure.
    History history{};  ///< Cumulative work and successful measurements.
    double frequency{}; ///< Largest measured standardized rate of motion.

    /**
     * @brief Evaluate the supplied path while charging the work budget.
     * @param t Offset in seconds.
     * @return Time sample or explicit fault.
     */
    std::expected<Point, Error> at(double t) {
        if (work.samples >= options.max_samples) return std::unexpected(Error::work_limit);
        ++work.samples;
        const auto state = path(t);
        if (!state) return error_of(state);
        const auto field = detail::prepare(*state, radius, nullptr);
        if (!field) return error_of(field);
        frequency = std::max(frequency, field->frequency);
        const auto result =
            detail::angular(*field, options.surface, options.max_nodes - history.nodes, &work);
        if (!result) return error_of(result);
        history.nodes += result->diagnostic.nodes;
        history.quality.nonpositive_directions += field->nonpositive;
        history.quality.negative_directions += field->negative;
        ++history.quality.evaluations;
        history.quality.underflow |= result->diagnostic.underflow;
        history.quality.angular_delta =
            std::max(history.quality.angular_delta, result->diagnostic.refinement_delta);
        return Point{t, result->diagnostic};
    }

    /**
     * @brief Refine a grid maximum by comparing the two half-bracket midpoints.
     * @param best Highest sampled point so far.
     * @param left Earlier bracket edge in seconds.
     * @param right Later bracket edge in seconds.
     * @return Numerical maximum or fault during a probe.
     */
    std::expected<Peak, Error> refine(Point best, double left, double right) {
        for (unsigned i = 0; i < options.peak_iterations; ++i) {
            const double a = std::midpoint(left, best.time_s),
                         b = std::midpoint(best.time_s, right);
            if (!(left < a && a < best.time_s && best.time_s < b && b < right)) break;
            const auto x = at(a);
            if (!x) return error_of(x);
            const auto y = at(b);
            if (!y) return error_of(y);
            history.probes += 2;
            if (x->rate.per_s > best.rate.per_s && x->rate.per_s >= y->rate.per_s) {
                right = best.time_s;
                best = *x;
            } else if (y->rate.per_s > best.rate.per_s) {
                left = best.time_s;
                best = *y;
            } else {
                left = a;
                right = b;
            }
        }
        return Peak{best.time_s, best.rate.per_s, left, right, false};
    }

    /**
     * @brief Find local maxima while coalescing exactly equal plateaus.
     * @return Successful completion or the first peak refinement error.
     */
    std::expected<void, Error> maxima() {
        const auto& points = history.samples;
        const auto last = points.size() - 1;
        for (std::size_t i = 0; i <= last; ++i) {
            const auto& p = points[i];
            if (p.rate.per_s == 0) continue;
            std::size_t j = i;
            while (j < last && points[j + 1].rate.per_s == p.rate.per_s)
                ++j;
            if ((!i || points[i - 1].rate.per_s < p.rate.per_s) &&
                (j == last || points[j + 1].rate.per_s < p.rate.per_s)) {
                if (!i || j == last) {
                    history.peaks.push_back({p.time_s, p.rate.per_s, points[i ? i - 1 : i].time_s,
                                             points[j == last ? j : j + 1].time_s, true});
                } else {
                    const auto peak =
                        refine(points[i + (j - i) / 2], points[i - 1].time_s, points[j + 1].time_s);
                    if (!peak) return error_of(peak);
                    history.peaks.push_back(*peak);
                }
            }
            i = j;
        }
        return {};
    }
};

/// @brief Refine nested composite Simpson meshes before refining positive local maxima.
/// @param path State provider for this segment.
/// @param window Clipped integration limits.
/// @param radius_m Positive sphere radius in meters.
/// @param options Remaining budget for this segment.
/// @param[out] work Attempted samples and refinement diagnostics.
/// @return History or the first failure in this segment.
std::expected<History, Error> integrate_piece(const Path& path, Window window, double radius_m,
                                              Options options, Work& work) {
    const auto [begin, end] = window;
    const double duration = end - begin;
    if (!path || !std::isfinite(duration) || duration <= 0 || !valid(options) ||
        !std::isfinite(radius_m) || radius_m <= 0)
        return std::unexpected(Error::invalid_input);
    const auto panels = std::ceil(duration / options.max_step_s);
    if (panels > static_cast<double>(options.max_samples) || panels > 1'000'000)
        return std::unexpected(Error::work_limit);
    std::size_t n = std::max<std::size_t>(2, static_cast<std::size_t>(panels));
    n += n % 2;
    Study study{path, radius_m, options, work};
    auto& h = study.history;
    double previous = 0;
    unsigned stable = 0;
    for (unsigned level = 0; level <= options.max_refinements; ++level) {
        if (n >= options.max_samples) return std::unexpected(Error::work_limit);
        std::vector<Point> mesh(n + 1);
        detail::Sum sum{};
        for (std::size_t i = 0; i <= n; ++i) {
            if (level && i % 2 == 0)
                mesh[i] = h.samples[i / 2];
            else {
                const auto t =
                    std::lerp(begin, end, static_cast<double>(i) / static_cast<double>(n));
                const auto point = study.at(t);
                if (!point) return error_of(point);
                mesh[i] = *point;
            }
            if (i && mesh[i].time_s <= mesh[i - 1].time_s)
                return std::unexpected(Error::numerical_range);
            const auto weight = (i == 0 || i == n) ? 1. : (i % 2 ? 4. : 2.);
            sum.push(weight * mesh[i].rate.per_s);
        }
        h.samples = std::move(mesh);
        const double step = duration / static_cast<double>(n);
        const double nc = sum.value * (step / 3.);
        if (!std::isfinite(nc) || (nc == 0 && sum.value > 0))
            return std::unexpected(Error::numerical_range);
        h.refinement_delta = std::abs(nc - previous);
        h.refinements = level;
        work.refinements = level;
        if (level) work.time_delta = h.refinement_delta;
        stable = level && h.refinement_delta <=
                              options.absolute_tolerance + options.relative_tolerance * nc
                     ? stable + 1
                     : 0;
        if (stable >= 2 && step * study.frequency <= 1.) {
            if (nc == 0 && std::any_of(h.samples.begin(), h.samples.end(),
                                       [](const Point& p) { return p.rate.underflow; }))
                return std::unexpected(Error::numerical_range);
            auto status = study.maxima();
            if (!status) return error_of(status);
            h.evidence = *interpret(nc, options.probability);
            h.quality.converged = true;
            h.quality.omitted_upper = 0.;
            return std::move(h);
        }
        previous = nc;
        n *= 2;
    }
    return std::unexpected(Error::time_convergence);
}

/// @brief Round a nonnegative interval endpoint toward zero.
/// @param x Computed endpoint.
/// @return Lower bound after a single operation.
double down(double x) noexcept {
    return std::nextafter(std::max(x, 0.), 0.);
}
/// @brief Round a nonnegative interval endpoint upward.
/// @param x Computed endpoint.
/// @return Upper bound after a single operation.
double up(double x) noexcept {
    return std::nextafter(x, std::numeric_limits<double>::infinity());
}
/// @brief Bound the integral independently of Simpson convergence by left-end rectangles.
/// @param h Final samples in chronological order.
/// @param v Provider guarantees on the physical rate and nodal errors.
/// @return Conditional bounds, absent on range failure or contradictory measurements.
std::optional<CountBounds> enclose(const History& h, Variation v) noexcept {
    CountBounds count{};
    // Propagate the feasible range at each node. Pairwise agreement alone
    // cannot rule out gradual drift across many overlapping uncertainty bands.
    const auto first = h.samples.front().rate.per_s;
    double low = down(first - v.node_error_per_s), high = up(first + v.node_error_per_s);
    for (std::size_t i = 1; i < h.samples.size(); ++i) {
        const auto& a = h.samples[i - 1];
        const auto& b = h.samples[i];
        const auto dt = b.time_s - a.time_s;
        const double change = up(v.slope_per_s2 * up(dt));
        const double lower = down(low - change), upper = up(high + change);
        low = std::max(lower, down(b.rate.per_s - v.node_error_per_s));
        high = std::min(upper, up(b.rate.per_s + v.node_error_per_s));
        if (low > high) return {};
        count.low = down(count.low + down(lower * down(dt)));
        count.high = up(count.high + up(upper * up(dt)));
        if (!std::isfinite(count.high)) return {};
    }
    return count;
}
} // namespace

std::expected<History, Error> integrate(const Path& path, Window window, HardBodyRadius radius,
                                        Options options) {
    const double radius_m = radius.meters;
    Work work;
    return integrate_piece(path, window, radius_m, options, work);
}

std::expected<Coverage, Error> integrate_supported(std::span<const Piece> pieces, Window window,
                                                   HardBodyRadius radius, Options options) {
    const double radius_m = radius.meters;
    return integrate_supported(pieces, window, radius, options, {});
}

std::expected<Coverage, Error> integrate_supported(std::span<const Piece> pieces, Window window,
                                                   HardBodyRadius radius, Options options,
                                                   std::span<const Omission> omissions) {
    const double radius_m = radius.meters;
    if (!valid(options) || !(radius_m > 0.) || !std::isfinite(radius_m) ||
        !std::isfinite(window.end_s - window.begin_s) || !(window.begin_s < window.end_s))
        return std::unexpected(Error::invalid_input);
    double end = -std::numeric_limits<double>::infinity();
    for (const auto& piece : pieces) {
        if (!piece.path || !std::isfinite(piece.window.end_s - piece.window.begin_s) ||
            piece.window.begin_s < end || !(piece.window.begin_s < piece.window.end_s))
            return std::unexpected(Error::invalid_input);
        if (const auto& v = piece.variation;
            v && (!(v->slope_per_s2 >= 0.) || !std::isfinite(v->slope_per_s2) ||
                  !(v->node_error_per_s >= 0.) || !std::isfinite(v->node_error_per_s)))
            return std::unexpected(Error::invalid_input);
        end = piece.window.end_s;
    }
    // Reject unmatched, duplicate or partial gap claims before invoking any provider.
    auto cursor = window.begin_s;
    auto pending = omissions;
    const auto check_gap = [&](double until) {
        if (pending.empty() || pending.front().window.begin_s >= until) return true;
        const auto& claim = pending.front();
        if (cursor >= until || claim.window.begin_s != cursor || claim.window.end_s != until ||
            !(claim.upper >= 0.) || !std::isfinite(claim.upper))
            return false;
        pending = pending.subspan(1);
        return true;
    };
    for (const auto& piece : pieces) {
        if (piece.window.end_s <= window.begin_s || piece.window.begin_s >= window.end_s) continue;
        if (!check_gap(std::max(piece.window.begin_s, window.begin_s)))
            return std::unexpected(Error::invalid_input);
        cursor = std::min(piece.window.end_s, window.end_s);
    }
    if (!check_gap(window.end_s) || !pending.empty()) return std::unexpected(Error::invalid_input);
    cursor = window.begin_s;
    Coverage result;
    result.omitted_upper = 0.;
    detail::Sum sum{};
    CountBounds combined{};
    bool complete = true, bounded = true;
    auto gap = [&](double until) {
        if (cursor < until) {
            result.cells.push_back({{cursor, until}, {}, {}, true});
            if (!omissions.empty() && omissions.front().window.begin_s == cursor) {
                const auto upper = omissions.front().upper;
                result.cells.back().omitted_upper = upper;
                if (result.omitted_upper && upper > 0.) {
                    auto& sum_upper = *result.omitted_upper;
                    sum_upper = sum_upper == 0. ? upper : up(sum_upper + upper);
                    if (!std::isfinite(sum_upper)) result.omitted_upper.reset();
                }
                omissions = omissions.subspan(1);
            } else
                result.omitted_upper.reset();
            complete = false;
        }
    };
    for (const auto& piece : pieces) {
        const Window w{std::max(piece.window.begin_s, window.begin_s),
                       std::min(piece.window.end_s, window.end_s)};
        if (!(w.begin_s < w.end_s)) continue;
        gap(w.begin_s);
        cursor = w.end_s;
        auto& cell = result.cells.emplace_back(w);
        cell.variation = piece.variation;
        auto h = integrate_piece(piece.path, w, radius_m, options, cell.work);
        options.max_samples -= cell.work.samples;
        options.max_nodes -= cell.work.nodes;
        if (!h) {
            cell.error = h.error();
            result.omitted_upper.reset();
            bounded = complete = false;
            continue;
        }
        sum.push(h->evidence.nc);
        if (piece.variation && !h->quality.underflow)
            h->quality.numerical = enclose(*h, *piece.variation);
        if (const auto& b = h->quality.numerical) {
            combined.low = down(combined.low + b->low);
            combined.high = up(combined.high + b->high);
        } else
            bounded = false;
        cell.history = std::move(*h);
    }
    gap(window.end_s);
    if (bounded && std::isfinite(combined.high) &&
        std::ranges::any_of(result.cells,
                            [](const auto& cell) { return cell.history.has_value(); }))
        result.supported_numerical = combined;
    if (complete) {
        const auto total = interpret(sum.value, options.probability);
        if (!total) return std::unexpected(Error::numerical_range);
        result.total = *total;
        result.numerical = result.supported_numerical;
    }
    return result;
}
} // namespace conjkit::rates
