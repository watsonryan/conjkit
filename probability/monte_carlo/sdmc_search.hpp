/**
 * @file sdmc_search.hpp
 * @brief Locate continuous range minima and sphere entries with relative acceleration bounds.
 * @author Watson
 */
#pragma once
#include "sdmc_internal.hpp"

#include <limits>

namespace conjkit::sdmc::detail {
/// @brief Secondary minus primary vector.
/// @param b Secondary value.
/// @param a Primary value.
/// @return Relative vector.
inline Vec3 difference(const Vec3& b, const Vec3& a) noexcept {
    return {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
}

/// @brief Euclidean norm.
/// @param v Three components.
/// @return Vector length.
inline double norm(const Vec3& v) noexcept {
    return std::hypot(v[0], v[1], v[2]);
}

/// @brief Inner product.
/// @param a Left vector.
/// @param b Right vector.
/// @return Scalar product.
inline double dot(const Vec3& a, const Vec3& b) noexcept {
    return std::fma(a[0], b[0], std::fma(a[1], b[1], a[2] * b[2]));
}

/// @brief State at a node of the continuous event search.
struct Point {
    Pair state;      ///< Cartesian states at this node.
    double time;     ///< Elapsed seconds.
    double distance; ///< Separation in meters.
    double speed;    ///< Relative speed in m/s.
    double slope;    ///< Derivative of half the squared range in m²/s.
    double guard{std::numeric_limits<double>::infinity()}; ///< Local range uncertainty, if tighter.
    double slope_error{}; ///< Extra slope error for a bounded local expansion.
};

/// @brief Recover scalar diagnostics from a propagated pair.
/// @param state Cartesian states.
/// @param t Elapsed time in seconds.
/// @return Search node or a numerical fault.
inline std::expected<Point, Error> point(const Pair& state, double t) noexcept {
    const auto r = difference(state[1].position_m, state[0].position_m);
    const auto v = difference(state[1].velocity_mps, state[0].velocity_mps);
    Point p{state, t, norm(r), norm(v), dot(r, v)};
    if (!std::isfinite(p.distance) || !std::isfinite(p.speed) || !std::isfinite(p.slope))
        return std::unexpected(Error::numerical_range);
    return p;
}

/// @brief Bounds on relative acceleration and the coefficients of a relative jerk bound.
struct Derivatives {
    double acceleration;      ///< Norm bound in m/s².
    double velocity_factor{}; ///< Jerk per unit relative speed.
    double position_factor{}; ///< Jerk per unit relative range.
    double jerk{};            ///< Additional absolute jerk bound in m/s³.
};

/// @brief Chronological segment search. Every accepted entry lies on a decreasing range branch.
struct Search {
    Window window;      ///< Complete search interval and contact radius.
    Options options;    ///< Absolute time resolution and output binning.
    Statistics* stats;  ///< Optional shared output, valid only after all trials succeed.
    Trial result;       ///< Best state and events so far.
    double least_lower; ///< Smallest lower range bound across candidates.
    double least_upper; ///< Smallest upper range bound across candidates.

    /// @brief Initialize with the state at the requested window start.
    /// @param initial Epoch states before propagation.
    /// @param left Cartesian evaluation at the first instant.
    /// @param w Observation window.
    /// @param settings Timing controls.
    /// @param totals Optional timing output.
    Search(const Pair& initial, const Point& left, Window w, Options settings,
           Statistics* totals) noexcept
        : window(w), options(settings), stats(totals),
          result{initial, left.state, left.time, left.distance},
          least_lower(left.distance - std::min(left.guard, w.guard_m)),
          least_upper(left.distance + std::min(left.guard, w.guard_m)) {
        if (left.distance <= window.radius_m) {
            result.initial_overlap = true;
            record(result, stats, window, options.bins, left.time);
        }
    }

    /// @brief Retain the best encountered state in chronological order.
    /// @param p Candidate endpoint or internal minimum.
    void update(const Point& p) noexcept {
        // The tightest estimate and the smallest possible range may occur on different passes.
        const double guard = std::min(p.guard, window.guard_m);
        least_lower = std::min(least_lower, p.distance - guard);
        least_upper = std::min(least_upper, p.distance + guard);
        if (p.distance < result.distance_m) {
            result.distance_m = p.distance;
            result.closest_s = p.time;
            result.closest = p.state;
        }
    }

    /// @brief Locate a bracketed entry on the descending branch before a known minimum.
    /// @tparam Motion Evaluator from elapsed seconds to a checked point.
    /// @param a Earlier state outside.
    /// @param b Later state inside.
    /// @param at Continuous motion evaluator.
    /// @return Success or an evaluation or time resolution error.
    template <class Motion>
    std::expected<void, Error> enter(Point a, Point b, const Motion& at) noexcept {
        if (b.distance != window.radius_m) {
            for (unsigned i = 0; b.time - a.time > options.time_tolerance_s; ++i) {
                const double t = std::midpoint(a.time, b.time);
                if (i >= 80 || t == a.time || t == b.time)
                    return std::unexpected(Error::no_convergence);
                const auto p = at(t);
                if (!p) return std::unexpected(p.error());
                if (p->distance <= window.radius_m)
                    b = *p;
                else
                    a = *p;
            }
        }
        record(result, stats, window, options.bins, b.time);
        return {};
    }

    /// @brief Locate the unique stationary point of a strictly convex squared range.
    /// @tparam Motion Checked motion evaluator.
    /// @param a Earlier state with negative slope.
    /// @param b Later state with positive slope.
    /// @param at Motion evaluator.
    /// @param rate Strictly positive lower bound on the slope derivative.
    /// @return Best bracketed point or a numerical error.
    template <class Motion>
    std::expected<Point, Error> minimum(Point a, Point b, const Motion& at,
                                        double rate) const noexcept {
        // A positive derivative lower bound for g gives a lower bound
        // d_min² >= d² - g² / rate. A loose time tolerance must never
        // hide a short crossing between the brackets.
        const auto resolved = [&](const Point& p) {
            const double guard = std::min(p.guard, window.guard_m);
            if (p.distance + guard <= window.radius_m) return true;
            const double lower = p.distance - guard;
            if (lower <= window.radius_m) return false;
            return (std::abs(p.slope) + p.slope_error) / std::sqrt(rate) <
                   std::sqrt(lower - window.radius_m) * std::sqrt(lower + window.radius_m);
        };
        bool ambiguous = false;
        for (unsigned i = 0; i < 80; ++i) {
            const double fraction = -a.slope / (b.slope - a.slope);
            const bool bisect = ambiguous ? i % 2 == 1 : i % 4 == 3;
            double t = std::lerp(a.time, b.time, bisect ? .5 : fraction);
            const auto best = std::abs(a.slope) < std::abs(b.slope) ? a : b;
            if (t == a.time || t == b.time) {
                t = std::midpoint(a.time, b.time);
                if (t == a.time || t == b.time) {
                    if (b.time - a.time > options.time_tolerance_s)
                        return std::unexpected(Error::no_convergence);
                    if (resolved(best)) return best;
                    return std::unexpected(Error::unresolved_contact);
                }
            }
            const auto p = at(t);
            if (!p) return std::unexpected(p.error());
            if (std::abs(p->slope) <= rate * options.time_tolerance_s ||
                b.time - a.time <= options.time_tolerance_s) {
                if (resolved(*p)) return *p;
                ambiguous = true;
            }
            if (!p->slope) return std::unexpected(Error::unresolved_contact);
            if (p->slope < 0)
                a = *p;
            else
                b = *p;
        }
        return std::unexpected(b.time - a.time <= options.time_tolerance_s
                                   ? Error::unresolved_contact
                                   : Error::no_convergence);
    }

    /// @brief Scan in chronological order, subdividing when the slope cannot be resolved.
    /// @tparam Motion Checked motion evaluator.
    /// @tparam Bound Bound on the norm of relative acceleration.
    /// @param a Left endpoint.
    /// @param b Right endpoint.
    /// @param at Motion evaluator within this segment.
    /// @param acceleration Function of endpoints returning the acceleration bound.
    /// @param depth Number of dyadic subdivisions on the current path.
    /// @return Success or an unresolved work, numerical or contact error.
    template <class Motion, class Bound>
    std::expected<void, Error> scan(const Point& a, const Point& b, const Motion& at,
                                    const Bound& acceleration, unsigned depth = 0) noexcept {
        if (result.intervals == window.max_intervals || depth > 60)
            return std::unexpected(Error::unresolved_contact);
        ++result.intervals;
        const double h = b.time - a.time;
        const auto envelope = acceleration(a, b);
        const double acc = envelope.acceleration;
        const double dr = acc * h * h / 8.;
        const double rmax = std::max(a.distance, b.distance) + dr;
        const double high = std::min(a.speed, b.speed) + acc * h;
        const double low = std::max(0., std::max(a.speed, b.speed) - acc * h);
        const double curvature = acc * rmax;
        const double slope_bound = high * high + curvature;
        if (!std::isfinite(slope_bound) || !std::isfinite(rmax) || !(acc >= 0))
            return std::unexpected(Error::numerical_range);
        // g = r.v, g' = v.v + r.a. A strictly increasing g gives one minimum at most.
        // For a shallow minimum the two terms in g' may nearly cancel. Bound
        // g'' = 3 v.a + r.jerk to enclose both g' around the secant and
        // g around the linear interpolant of the endpoint slopes.
        const double jerk =
            envelope.jerk + envelope.velocity_factor * high + envelope.position_factor * rmax;
        const double second = 3 * high * acc + rmax * jerk;
        const double secant = (b.slope - a.slope) / h;
        const double uncertainty = second * h * .5 + (a.slope_error + b.slope_error) / h;
        const double rate = std::max(low * low - curvature, secant - uncertainty);
        const bool convex = rate > 0;
        const bool concave = secant + uncertainty < 0;
        const double slope_error = std::max(a.slope_error, b.slope_error);
        const double spread = second * h * h / 8 + slope_error;
        const bool monotone =
            std::max(std::abs(a.slope), std::abs(b.slope)) > slope_bound * h + slope_error ||
            std::min(a.slope, b.slope) > spread || std::max(a.slope, b.slope) < -spread;
        const bool single_peak =
            concave && (a.distance > window.radius_m || b.distance > window.radius_m ||
                        rmax < window.radius_m);
        if (convex || single_peak || monotone || high == 0) {
            Point p = b;
            if (convex && a.slope < 0 && b.slope > 0) {
                auto min = minimum(a, b, at, rate);
                if (!min) return std::unexpected(min.error());
                p = *min;
                update(p);
            }
            if (a.distance > window.radius_m && p.distance <= window.radius_m) {
                auto status = enter(a, p, at);
                if (!status) return status;
            }
            update(b);
            return {};
        }
        // A speed envelope suffices to skip intervals too far to improve the minimum or enter.
        const double lower = std::min(a.distance, b.distance) - high * h * .5;
        if (lower > std::max(result.distance_m, window.radius_m + window.guard_m)) return {};
        if (h <= options.time_tolerance_s) {
            const double margin = high * h * .5 + window.guard_m;
            if (lower <= window.radius_m + window.guard_m &&
                std::max(a.distance, b.distance) + margin >= window.radius_m)
                return std::unexpected(Error::unresolved_contact);
            update(b);
            return {};
        }
        const double t = std::midpoint(a.time, b.time);
        if (t == a.time || t == b.time) return std::unexpected(Error::no_convergence);
        const auto mid = at(t);
        if (!mid) return std::unexpected(mid.error());
        auto first = scan(a, *mid, at, acceleration, depth + 1);
        if (!first) return first;
        return scan(*mid, b, at, acceleration, depth + 1);
    }

    /// @brief Apply the uncertainty guard to the final contact classification.
    /// @return Complete diagnostics or explicit ambiguity.
    std::expected<Trial, Error> finish() const noexcept {
        if (result.entry_s ? least_upper > window.radius_m : least_lower <= window.radius_m)
            return std::unexpected(Error::unresolved_contact);
        return result;
    }
};
} // namespace conjkit::sdmc::detail
