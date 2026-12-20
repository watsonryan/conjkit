/**
 * @file ephemeris_pc.cpp
 * @brief Traverse two sampled timelines without extrapolation and integrate inward crossings.
 * @author Watson
 */
#include <conjkit/ephemeris_pc.hpp>
#include <conjkit/io/trajectory.hpp>
#include <conjkit/uncertainty.hpp>
#include "ephemeris_covariance.hpp"
#include "ephemeris_orbit.hpp"
#include "ephemeris_orbit_bounds.hpp"
#include "ephemeris_positivity.hpp"
#include "ephemeris_search.hpp"
#include <numeric>

#include <algorithm>
#include <cmath>
#include <utility>
#include <variant>

namespace conjkit::ephemeris_pc {
namespace {
using trajectory::Profile;

/// @brief Largest exact integer nanosecond span admitted for binary64 interpolation.
constexpr std::uint64_t largest_step = 1ULL << 53;

/**
 * @brief Difference of ordered epochs without signed overflow.
 * @param start Earlier TAI instant.
 * @param end Later TAI instant.
 * @return Elapsed integer nanoseconds.
 */
std::uint64_t elapsed(Instant start, Instant end) noexcept {
    return static_cast<std::uint64_t>(end.tai_ns) - static_cast<std::uint64_t>(start.tai_ns);
}

/**
 * @brief Require an ordered grid before any interval evaluation.
 * @param track Track to inspect.
 * @return True for at least two strictly increasing timestamps.
 */
bool ordered(Track track) noexcept {
    if (track.samples.size() < 2) return false;
    for (std::size_t i = 1; i < track.samples.size(); ++i)
        if (track.samples[i - 1].epoch >= track.samples[i].epoch) return false;
    return true;
}

/**
 * @brief Locate the first sample strictly after the current edge.
 * @param track Ordered source ephemeris.
 * @param t Current merged time.
 * @return Index of the next knot, or the sample count at the right end.
 */
std::size_t next(Track track, Instant t) noexcept {
    const auto after =
        std::upper_bound(track.samples.begin(), track.samples.end(), t,
                         [](Instant epoch, const Sample& sample) { return epoch < sample.epoch; });
    return static_cast<std::size_t>(after - track.samples.begin());
}

/// @brief Source step bracketing one merged segment.
struct Step {
    const Sample& left;  ///< Earlier source sample.
    const Sample& right; ///< Later source sample.
    double duration;     ///< Full source spacing in SI seconds.
    double first;        ///< Interpolation parameter at the segment start.
    double last;         ///< Interpolation parameter at the segment end.
    Profile profile{};   ///< Mean interpolation declared by the source, if any.

    /**
     * @brief Evaluate the mean and its derivative relative to a local position origin.
     * @param u Fraction of the original source step, from zero to one.
     * @param origin Inertial reference position in meters to subtract before interpolation.
     * @return Mean Cartesian state with the one-sided velocity on linear steps.
     */
    CartesianState mean(double u, Vec3 origin) const noexcept {
        CartesianState result{};
        for (int i = 0; i < 3; ++i) {
            const double x = left.state.position_m[i], y = right.state.position_m[i];
            const double a = left.state.velocity_mps[i], b = right.state.velocity_mps[i];
            const double delta = y - x;
            if (profile == Profile::linear) {
                result.position_m[i] = std::lerp(x - origin[i], y - origin[i], u);
                result.velocity_mps[i] = delta / duration;
                continue;
            }
            const double c = 3 * delta - duration * (2 * a + b), d = duration * (a + b) - 2 * delta;
            result.position_m[i] =
                u == 1 ? y - origin[i] : (x - origin[i]) + u * (duration * a + u * (c + u * d));
            result.velocity_mps[i] = u == 1 ? b : a + u * (2 * c + 3 * u * d) / duration;
        }
        return result;
    }
};

/// @brief Original mean and covariance supports of one object, clipped to the same interval.
struct Supports {
    const Step& state;       ///< State interpolation, including the original mean profile.
    const Step& uncertainty; ///< Covariance interpolation on its own source time grid.

    /// @brief Evaluate linear position covariance independently of the nominal state.
    /// @param f Fraction of the merged segment.
    /// @param origin Common inertial position to subtract.
    /// @return Mean, linear position covariance and half its derivative.
    rates::Flow interpolate(double f, Vec3 origin) const noexcept {
        rates::Flow result{};
        result.mean = state.mean(std::lerp(state.first, state.last, f), origin);
        const auto u = std::lerp(uncertainty.first, uncertainty.last, f);
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                const double p = (*uncertainty.left.position_m2)[i][j];
                const double q = (*uncertainty.right.position_m2)[i][j];
                result.position_m2[i][j] = std::lerp(p, q, u);
                result.velocity_position_m2ps[i][j] = .5 * (q - p) / uncertainty.duration;
            }
        }
        return result;
    }
};

/**
 * @brief Preserve the complete source step while clipping its domain to a segment.
 * @param track Ordered ephemeris with both bracketing knots available.
 * @param i Index of the later source sample.
 * @param s Subinterval covered by the two source samples.
 * @param profile Optional declared mean interpolation.
 * @return Source step and clipped parameter range.
 */
Step step(Track track, std::size_t i, const Segment& s,
          Profile profile = Profile::unspecified) noexcept {
    const auto& left = track.samples[i - 1];
    const auto& right = track.samples[i];
    const double ns = static_cast<double>(elapsed(left.epoch, right.epoch));
    return {left,
            right,
            ns * 1e-9,
            static_cast<double>(elapsed(left.epoch, s.begin)) / ns,
            static_cast<double>(elapsed(left.epoch, s.end)) / ns,
            profile};
}

/**
 * @brief Combine independent positional marginals under deterministic relative error transport.
 * @param a Primary source step.
 * @param b Secondary source step.
 * @param fraction Time fraction on the common segment.
 * @return Relative mean, covariance and conditional velocity field.
 */
rates::Flow relative(Supports a, Supports b, double fraction) noexcept {
    const auto origin = a.state.left.state.position_m;
    const auto p = a.interpolate(fraction, origin);
    auto r = b.interpolate(fraction, origin);
    for (int i = 0; i < 3; ++i) {
        r.mean.position_m[i] -= p.mean.position_m[i];
        r.mean.velocity_mps[i] -= p.mean.velocity_mps[i];
        for (int j = 0; j < 3; ++j) {
            r.position_m2[i][j] += p.position_m2[i][j];
            r.velocity_position_m2ps[i][j] += p.velocity_position_m2ps[i][j];
        }
    }
    return r;
}

/// @brief Materialize a marginal at one full-state source knot.
/// @param sample Source knot with position and velocity covariances.
/// @return Cartesian state and marginal blocks.
rates::Gaussian distribution(const Sample& sample) noexcept {
    return {sample.state, *sample.position_m2, sample.velocity->cross_m2ps,
            sample.velocity->marginal_m2ps2};
}

/// @brief Check all four original uncertainty knots before clipping or constructing a model.
/// @param a Primary covariance bracket.
/// @param b Secondary covariance bracket.
/// @param transport Explicit choice of uncertainty model.
/// @param[out] s Segment receiving the two source dimension flags.
/// @param orbital Allow singular source modes for orbital conditioning only.
/// @return The first missing, mismatched or invalid input, if any.
std::optional<Status> covariance_issue(const Step& a, const Step& b, Transport transport,
                                       Segment& s, bool orbital = false) {
    const bool reduced = transport == Transport::position_only;
    bool missing = false;
    const std::array brackets{&a, &b};
    for (unsigned i = 0; i < brackets.size(); ++i) {
        for (const auto* knot : {&brackets[i]->left, &brackets[i]->right}) {
            if (!knot->position_m2)
                missing = true;
            else if (knot->velocity.has_value() == reduced)
                s.covariance_mismatch[i] = true;
        }
    }
    if (missing) return Status::missing_covariance;
    if (s.covariance_mismatch[0] || s.covariance_mismatch[1])
        return reduced ? Status::unexpected_velocity_covariance
                       : Status::missing_velocity_covariance;
    for (const auto* knot : {&a.left, &a.right, &b.left, &b.right}) {
        // Positive definite endpoints imply positive definiteness of the linear marginal.
        if (reduced) {
            if (!rates::condition({knot->state, *knot->position_m2})) return Status::invalid_sample;
        } else if (orbital) {
            if (!trajectory::valid_covariance(orbit::source_matrix(*knot)))
                return Status::invalid_sample;
        } else if (!rates::condition(distribution(*knot))) {
            return Status::invalid_sample;
        }
    }
    return {};
}
/// @brief One full-state step with its joint covariance path prepared once per segment.
struct FullStep {
    const Step& step; ///< Source interval including the original time origin.
    const Step&
        uncertainty; ///< Unrestricted original covariance support, independent of state knots.
    bool ballistic;  ///< Caller-selected constant random velocity model.
    covariance::Controls curve{
        covariance::curve(distribution(uncertainty.left), distribution(uncertainty.right),
                          uncertainty.duration)}; ///< Joint covariance polynomial.

    /// @brief Evaluate the mean and covariance at a common instant.
    /// @param fraction Relative time in the merged integration interval.
    /// @param origin Common position origin in meters.
    /// @return Joint Gaussian with the velocity-position block matching the covariance derivative.
    rates::Gaussian at(double fraction, Vec3 origin) const noexcept {
        const double u = std::lerp(step.first, step.last, fraction);
        const double v = std::lerp(uncertainty.first, uncertainty.last, fraction);
        auto result = ballistic ? covariance::ballistic(curve.front(), v * uncertainty.duration)
                                : covariance::evaluate(curve, v);
        result.mean = step.mean(u, origin);
        return result;
    }
};
/// @brief Evaluate the conditional flow of two independent full-state tracks.
/// @param a Primary source interval.
/// @param b Secondary source interval.
/// @param fraction Relative time in their overlap.
/// @return Relative conditional flow or a rejected covariance.
std::expected<rates::Flow, rates::Error> full_flow(const FullStep& a, const FullStep& b,
                                                   double fraction) noexcept {
    const auto origin = a.step.left.state.position_m;
    auto state = uncertainty::relative(a.at(fraction, origin), b.at(fraction, origin),
                                       encounter::Independent{});
    if (!state) {
        if (auto e = std::get_if<rates::Error>(&state.error())) return std::unexpected(*e);
        return std::unexpected(rates::Error::covariance);
    }
    return rates::condition(*state);
}
/// @brief Select a broad geometric closest time from the relative chord.
/// @param a Primary source interval.
/// @param b Secondary source interval.
/// @param duration Merged duration in seconds.
/// @param radius Combined hard-body radius in meters.
/// @param cutoff Approximate distance threshold in standard deviations.
/// @param[out] guard Endpoint uncertainty margin for the complete stencil check.
/// @return A seed time or absence for a remote interval.
std::optional<double> seed(const Step& a, const Step& b, double duration, double radius,
                           double cutoff, orbit::Exclusion& guard) noexcept {
    using namespace hall::detail;
    const auto x = relative({a, a}, {b, b}, 0.), y = relative({a, a}, {b, b}, 1.);
    const Vec3 r = x.mean.position_m, delta = minus(y.mean.position_m, r);
    const double length2 = dot(delta, delta);
    const double f = length2 == 0. ? .5 : std::clamp(-dot(r, delta) / length2, 0., 1.);
    const double distance = norm(minus(r, scale(delta, -f)));
    // Bound the cubic's deviation from its chord by the larger of its
    // two interior Bezier control offsets. Pad for higher-order interpolation.
    const auto bend = [&](Vec3 velocity) {
        return norm(minus(scale(velocity, duration), delta)) / 3.;
    };
    const double error = std::max(bend(x.mean.velocity_mps), bend(y.mean.velocity_mps));
    const auto sigma = [](const rates::Flow& q) {
        const auto& c = q.position_m2;
        return std::sqrt(c[0][0] + c[1][1] + c[2][2]);
    };
    guard = {{}, radius + 2. * cutoff * std::max(sigma(x), sigma(y))};
    if (distance > guard.threshold + 2. * error) return {};
    return f * duration;
}
/// @brief Center and clip a local orbital window with the linearized position metric.
/// @param pair Interpolated pair and model controls.
/// @param center Geometric seed time.
/// @param[out] guard Local projected support for checking each proposed exclusion.
/// @param duration Full merged duration in seconds.
/// @param[in,out] cell Interpolation and covariance diagnostics.
/// @return Numerical support in seconds. Empty support denotes a screened interval.
std::expected<rates::Window, rates::Error> support(const orbit::Pair& pair, double center,
                                                   double duration, orbit::Exclusion& guard,
                                                   Segment& cell) noexcept {
    using namespace hall::detail;
    const auto state = orbit::search_flow(pair, center, cell);
    if (!state) return std::unexpected(state.error());
    const auto& c = state->position_m2;
    const auto& r = state->mean.position_m;
    const auto& v = state->mean.velocity_mps;
    // Rows of the adjugate give inverse-weighted velocity and miss.
    const Covariance3 adj{{cross(c[1], c[2]), cross(c[2], c[0]), cross(c[0], c[1])}};
    const double determinant = dot(c[0], adj[0]);
    const auto g = map(adj, v);
    const double speed = dot(v, g);
    if (!(determinant > 0. && speed > 0.)) return rates::Window{0., duration};
    const double dt = -dot(g, r) / speed;
    const auto m = minus(r, scale(v, -dt)), normal = map(adj, m);
    const auto z = pair.options.tail_sigma;
    const double q = dot(m, normal);
    const double along = z * std::sqrt(determinant * speed) + pair.radius * norm(g);
    if (q > 0) {
        guard = {normal, z * std::sqrt(determinant * q) + pair.radius * norm(normal), g, along};
        if (q > guard.threshold) return rates::Window{};
    }
    guard = {g, along};
    const double half = (z * std::sqrt(determinant / speed) + pair.radius * norm(g) / speed) * 1.1;
    if (!std::isfinite(half) || !std::isfinite(dt))
        return std::unexpected(rates::Error::numerical_range);
    return rates::Window{std::max(0., center + dt - half), std::min(duration, center + dt + half)};
}
/// @brief Integrate interpolation sensitivity on the adopted time mesh.
/// @param pair Local orbital anchors.
/// @param history Blended Simpson history.
/// @param options Integration budget and angular controls.
/// @param[in,out] audit Covariance and directional limit diagnostics at all four corners.
/// @return Endpoint rate range integrals and mesh-sensitive root-sum-square deviation.
std::expected<Interpolation, rates::Error> spread(const orbit::Pair& pair,
                                                  const rates::History& history,
                                                  const rates::Options& options,
                                                  rates::Remediation& audit) {
    const auto& rows = history.samples;
    const auto step = (rows.back().time_s - rows.front().time_s) / (rows.size() - 1);
    Interpolation result{};
    double weighted_variation = 0., weighted_rate = 0.;
    std::size_t remaining = options.max_nodes - history.nodes;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const double t = rows[i].time_s, nominal = rows[i].rate.per_s;
        const auto a = orbit::estimates(pair.first, pair.second, t, pair.options.mu_m3_s2);
        const auto b = orbit::estimates(pair.third, pair.fourth, t, pair.options.mu_m3_s2);
        if (!a || !b) return std::unexpected(!a ? a.error() : b.error());
        double low = nominal, high = nominal, mean = 0., squared = 0.;
        for (unsigned k = 0; k < 4; ++k) {
            auto state =
                orbit::relative((*a)[k / 2], (*b)[k % 2], pair.radius, pair.options, audit);
            if (!state) return std::unexpected(state.error());
            const auto rate = rates::instantaneous_orbital(*state, pair.radius, options.surface,
                                                           pair.options.conditioning, audit);
            if (!rate) return std::unexpected(rate.error());
            if (rate->nodes > remaining) return std::unexpected(rates::Error::work_limit);
            remaining -= rate->nodes;
            const double q = rate->per_s;
            low = std::min(low, q);
            high = std::max(high, q);
            const auto delta = q - mean;
            mean += delta / (k + 1);
            squared += delta * (q - mean);
        }
        const double weight = step / 3. * (i == 0 || i + 1 == rows.size() ? 1. : i % 2 ? 4. : 2.);
        weighted_variation += weight * nominal * std::sqrt(std::max(0., squared / 3.));
        weighted_rate += weight * nominal * nominal;
        result.minimum_nc += weight * low;
        result.maximum_nc += weight * high;
        result.uncertainty =
            std::hypot(result.uncertainty, weight * std::sqrt(std::max(0., squared / 3.)));
    }
    if (weighted_rate > 0.)
        result.uncertainty = std::max(result.uncertainty,
                                      history.evidence.nc * (weighted_variation / weighted_rate));
    result.minimum_nc = std::min(result.minimum_nc, history.evidence.nc);
    result.maximum_nc = std::max(result.maximum_nc, history.evidence.nc);
    return result;
}
/// @brief Integrate a merged interval using orbital covariance transport.
/// @param a Primary orbit source.
/// @param i Right primary index.
/// @param b Secondary orbit source.
/// @param j Right secondary index.
/// @param radius Hard-body radius in meters.
/// @param options Timing and orbital settings.
/// @param[in,out] s Merged segment receiving screening and diagnostic data.
/// @return Blended rate history or typed numerical error.
std::expected<rates::History, rates::Error> orbital_history(Track a, std::size_t i, Track b,
                                                            std::size_t j, double radius,
                                                            const Options& options, Segment& s) {
    const auto& model = *options.orbital;
    const auto duration = orbit::offset(s.end, s.begin);
    const auto screened = [&] {
        s.screened = true;
        rates::History h{};
        h.evidence = *rates::interpret(0., options.integration.probability);
        h.samples = {{0., {}}, {duration * .5, {}}, {duration, {}}};
        if (model.diagnostics) s.interpolation.emplace();
        return h;
    };
    // A coarse distance estimate cannot validate missing or unusable interpolation support.
    auto l1 = orbit::anchor(a, i - 1, s.begin, options), r1 = orbit::anchor(a, i, s.begin, options);
    auto l2 = orbit::anchor(b, j - 1, s.begin, options), r2 = orbit::anchor(b, j, s.begin, options);
    for (const auto* q : {&l1, &r1, &l2, &r2})
        if (!*q) return std::unexpected(q->error());
    const orbit::Pair pair{*l1, *r1, *l2, *r2, radius, model};
    rates::Window window{0., duration};
    if (model.tail_sigma > 0.) {
        orbit::Exclusion guard{};
        const auto center =
            seed(step(a, i, s), step(b, j, s), duration, radius, model.tail_sigma, guard);
        rates::Window proposed{};
        if (center) {
            const auto range = support(pair, *center, duration, guard, s);
            if (!range) return std::unexpected(range.error());
            proposed = *range;
        }
        // The cubic seed and local tangent can each miss an interior visit.
        // Check both omitted tails against the actual five-knot model.
        if (proposed.begin_s >= proposed.end_s) {
            if (orbit::can_omit(pair, guard, 0., duration)) return screened();
        } else if (orbit::can_omit(pair, guard, 0., proposed.begin_s) &&
                   orbit::can_omit(pair, guard, proposed.end_s, duration)) {
            window = proposed;
        }
    }
    const auto path = [&](double t) -> std::expected<rates::Flow, rates::Error> {
        auto g = pair.at(t, s.remediation);
        if (!g) return std::unexpected(g.error());
        return rates::condition_orbital(*g, radius, model.conditioning, s.remediation);
    };
    auto history = rates::integrate(path, window, radius, options.integration);
    if (history) {
        s.remediation.nonpositive_directions += history->quality.nonpositive_directions;
        s.remediation.negative_directions += history->quality.negative_directions;
    }
    if (history && model.diagnostics) {
        const auto diagnostic = spread(pair, *history, options.integration, s.remediation);
        if (!diagnostic) return std::unexpected(diagnostic.error());
        s.interpolation = *diagnostic;
    }
    return history;
}
/// @brief Integrate two original joint covariance polynomials on one clipped time segment.
/// @param x First object's mean and covariance supports.
/// @param y Second object's independent supports.
/// @param radius Combined hard-body radius in meters.
/// @param options Numerical and physical settings.
/// @param[in,out] s Coverage record, populated only on success.
/// @return Computed history or an explicit reason the segment remains unresolved.
Status integrate_full(const FullStep& x, const FullStep& y, double radius, const Options& options,
                      Segment& s) {
    for (const auto* source : {&x, &y}) {
        const auto& path = source->curve;
        const auto& axis = source->uncertainty;
        if (source->ballistic && !covariance::closes(path.front(), path.back(), axis.duration))
            return Status::inconsistent_transport;
        const auto check = covariance::certify(path, elapsed(axis.left.epoch, axis.right.epoch),
                                               options.max_covariance_splits, source->ballistic);
        if (check == covariance::Check::invalid) return Status::invalid_interpolant;
        if (check != covariance::Check::valid) return Status::unresolved_interpolant;
    }
    const double duration = static_cast<double>(elapsed(s.begin, s.end)) * 1.e-9;
    auto result = rates::integrate([&](double t) { return full_flow(x, y, t / duration); },
                                   {0., duration}, radius, options.integration);
    if (!result) {
        s.fault = result.error();
        return Status::rate_failure;
    }
    s.history = std::move(*result);
    return Status::integrated;
}

/// @brief Integrate the requested nonorbital transport after checking both original brackets.
/// @param a Primary mean and covariance supports.
/// @param b Secondary mean and covariance supports.
/// @param radius Combined hard-body radius in meters.
/// @param options Explicit model and integration limits.
/// @param[in,out] s Merged segment receiving the history or failure reason.
/// @return Coverage status for this segment.
Status integrate_sampled(Supports a, Supports b, double radius, const Options& options,
                         Segment& s) {
    if (auto issue = covariance_issue(a.uncertainty, b.uncertainty, options.transport, s))
        return *issue;
    if (options.transport != Transport::position_only) {
        const bool ballistic = options.transport == Transport::ballistic;
        return integrate_full({a.state, a.uncertainty, ballistic},
                              {b.state, b.uncertainty, ballistic}, radius, options, s);
    }
    const double duration = static_cast<double>(elapsed(s.begin, s.end)) * 1.e-9;
    auto result = rates::integrate([&](double t) { return relative(a, b, t / duration); },
                                   {0., duration}, radius, options.integration);
    if (!result) {
        s.fault = result.error();
        return Status::rate_failure;
    }
    s.history = std::move(*result);
    return Status::integrated;
}

/**
 * @brief Evaluate one merged interval or explain why it is unavailable.
 * @param primary First track.
 * @param i Index of the next primary knot.
 * @param secondary Second track.
 * @param j Index of the next secondary knot.
 * @param radius Combined radius in meters.
 * @param options Source and work limits.
 * @param[in,out] s Requested segment, populated with any history or fault.
 * @return Coverage status for this segment.
 */
Status analyze(Track primary, std::size_t i, Track secondary, std::size_t j, double radius,
               const Options& options, Segment& s) {
    const bool p = i > 0 && i < primary.samples.size(), q = j > 0 && j < secondary.samples.size();
    if (!p) return q ? Status::missing_primary : Status::missing_both;
    if (!q) return Status::missing_secondary;
    if (primary.samples[i].gap_before) return Status::gap_primary;
    if (secondary.samples[j].gap_before) return Status::gap_secondary;
    const auto limit = static_cast<std::uint64_t>(options.max_spacing.count());
    if (elapsed(primary.samples[i - 1].epoch, primary.samples[i].epoch) > limit ||
        elapsed(secondary.samples[j - 1].epoch, secondary.samples[j].epoch) > limit)
        return Status::spacing_limit;
    const auto a = step(primary, i, s), b = step(secondary, j, s);
    if (!options.orbital) return integrate_sampled({a, a}, {b, b}, radius, options, s);
    if (auto issue = covariance_issue(a, b, options.transport, s,
                                      options.orbital->conditioning == rates::Conditioning::cara))
        return *issue;
    auto result = orbital_history(primary, i, secondary, j, radius, options, s);
    if (!result) {
        s.fault = result.error();
        return Status::rate_failure;
    }
    s.history = std::move(*result);
    return Status::integrated;
}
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
/// @brief Accumulate available counts and publish whole-window statements only for complete
/// coverage.
/// @param result Complete ordered interval inventory.
/// @param options Requested probability assumptions.
/// @return Final study or arithmetic failure.
std::expected<Report, Error> aggregate(Report result, const Options& options) {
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
/// @brief Validate controls shared by both sampled and ledger-backed studies.
/// @param radius_m Combined hard-body radius in meters.
/// @param options Requested physical and numerical controls.
/// @return True for a consistent study.
bool valid(double radius_m, const Options& options) noexcept {
    if (!(radius_m > 0) || !std::isfinite(radius_m) || options.max_spacing.count() <= 0 ||
        static_cast<std::uint64_t>(options.max_spacing.count()) > largest_step ||
        !rates::valid(options.integration))
        return false;
    if (options.orbital &&
        (!(options.orbital->mu_m3_s2 > 0) || !std::isfinite(options.orbital->mu_m3_s2) ||
         !(options.orbital->tail_sigma == 0. ||
           (options.orbital->tail_sigma >= 6. && options.orbital->tail_sigma <= 32.)) ||
         (options.orbital->conditioning != rates::Conditioning::cara &&
          options.orbital->conditioning != rates::Conditioning::strict) ||
         !options.orbital->iterations))
        return false;
    return options.transport == Transport::sampled ||
           (!options.orbital && (options.transport == Transport::ballistic ||
                                 options.transport == Transport::position_only));
}

/// @brief Include every requested segment while keeping incomplete evidence separate.
/// @param primary Ordered primary samples.
/// @param secondary Ordered secondary samples.
/// @param window Explicit closed analysis interval.
/// @param radius_m Combined radius in meters.
/// @param options Interpolation and integration settings.
/// @return Complete segment inventory or a structural error.
std::expected<Report, Error> analyze_window(Track primary, Track secondary, TcaWindow window,
                                            double radius_m, Options options) {
    if (!primary.object || !secondary.object || primary.object == secondary.object)
        return std::unexpected(Error::invalid_pair);
    if (primary.frame != secondary.frame ||
        (primary.frame != encounter::Frame::gcrf && primary.frame != encounter::Frame::eme2000))
        return std::unexpected(Error::invalid_frame);
    if (!ordered(primary) || !ordered(secondary)) return std::unexpected(Error::invalid_track);
    if (!valid(radius_m, options) || window.earliest() >= window.latest())
        return std::unexpected(Error::invalid_options);
    Report result{};
    result.primary = primary.object;
    result.secondary = secondary.object;
    result.radius_m = radius_m;
    result.transport = options.transport;
    for (auto t = window.earliest(); t < window.latest();) {
        if (result.segments.size() >= options.max_intervals)
            return std::unexpected(Error::interval_limit);
        const auto i = next(primary, t), j = next(secondary, t);
        auto& segment = result.segments.emplace_back();
        segment.begin = t;
        segment.end = window.latest();
        if (i < primary.samples.size())
            segment.end = std::min(segment.end, primary.samples[i].epoch);
        if (j < secondary.samples.size())
            segment.end = std::min(segment.end, secondary.samples[j].epoch);
        segment.status = analyze(primary, i, secondary, j, radius_m, options, segment);
        t = segment.end;
    }
    return aggregate(std::move(result), options);
}
/// @brief Split a Cartesian covariance into its original blocks.
/// @param epoch Original sample epoch.
/// @param state Unmodified nominal state.
/// @param matrix Position covariance or full state covariance.
/// @return A sample with the same covariance dimensions as the source.
Sample original(Instant epoch, const CartesianState& state,
                const CartesianCovariance& matrix) noexcept {
    Sample sample{epoch, state, position_block(matrix)};
    if (const auto* full = std::get_if<Covariance6>(&matrix)) {
        sample.velocity.emplace();
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j) {
                sample.velocity->cross_m2ps[i][j] = (*full)[i + 3][j];
                sample.velocity->marginal_m2ps2[i][j] = (*full)[i + 3][j + 3];
            }
    }
    return sample;
}

/// @brief Recover one original pair of independent supports from a normalized arc.
/// @param arc Supported state and covariance brackets in Cartesian SI units.
/// @param covariance Select covariance times instead of state times.
/// @return The two original samples, without inserting new observations.
std::array<Sample, 2> bracket(const trajectory::Arc& arc, bool covariance) noexcept {
    std::array<Sample, 2> samples{};
    for (unsigned k = 0; k < 2; ++k) {
        const auto& state = arc.state.samples[k];
        const auto& matrix = arc.covariance.samples[k];
        const auto t = covariance ? (k ? arc.covariance.end : arc.covariance.begin)
                                  : (k ? arc.state.end : arc.state.begin);
        samples[k] = original(t, state, matrix);
    }
    return samples;
}

/// @brief Collect co-temporal original anchors for the separate five-point orbital model.
struct Anchors {
    std::vector<Sample> knots{};      ///< Original synchronized samples, with source breaks marked.
    std::vector<std::size_t> right{}; ///< Later knot for each ledger interval. Zero if unsupported.
};

/// @brief Preserve original orbital stencils on the merged domain, excluding synthetic anchors.
/// @param source Original source arcs in ledger order.
/// @return Source support suitable for orbital interpolation.
Anchors anchors(const trajectory::Track& source) {
    Anchors result;
    // Consume only consecutive original knots from the same source segment. Anchor
    // construction still checks the original step lengths and all explicit breaks.
    const auto pad = [&](std::size_t segment, std::size_t index) -> const trajectory::Padding* {
        const auto it = std::ranges::lower_bound(
            source.padding, std::pair{segment, index}, {},
            [](const auto& row) { return std::pair{row.segment, row.index}; });
        if (it == source.padding.end() || it->segment != segment || it->index != index)
            return nullptr;
        return &*it;
    };
    const auto append = [&](const trajectory::Padding& p) {
        result.knots.push_back(original(p.sample.epoch, p.sample.state, p.covariance));
    };
    result.right.resize(source.arcs.size());
    for (std::size_t k = 0; k < source.arcs.size(); ++k) {
        const auto& a = source.arcs[k];
        if (a.status != trajectory::Status::available ||
            a.covariance_status != trajectory::Status::available || a.declared ||
            a.profile != Profile::cubic || a.state.begin != a.covariance.begin ||
            a.state.end != a.covariance.end)
            continue;
        const bool connected = k && result.right[k - 1] && !a.impulse_at_start &&
                               a.segment == source.arcs[k - 1].segment;
        if (connected && a.state.first == source.arcs[k - 1].state.first) {
            result.right[k] = result.right[k - 1];
            continue;
        }
        auto pair = bracket(a, false);
        if (!connected || result.knots.back().epoch != pair.front().epoch) {
            auto left = a.state.first;
            while (left && pad(a.segment, left - 1))
                --left;
            const auto start = result.knots.size();
            for (; left < a.state.first; ++left)
                append(*pad(a.segment, left));
            result.knots.push_back(pair.front());
            result.knots[start].gap_before = true;
        }
        result.right[k] = result.knots.size();
        result.knots.push_back(pair.back());
        for (auto index = a.state.first + 2;; ++index) {
            const auto* next = pad(a.segment, index);
            if (!next) break;
            append(*next);
        }
    }
    return result;
}

/// @brief Preserve both source dispositions while assigning the affected cell one primary reason.
/// @param status State or covariance coverage.
/// @param first True for the primary track.
/// @return Cell disposition when one of the two sources is unavailable.
Status unavailable(trajectory::Status status, bool first) noexcept {
    using S = trajectory::Status;
    switch (status) {
    case S::unsupported_interpolation:
        return Status::unsupported_interpolation;
    case S::unsupported_frame:
        return Status::unsupported_frame;
    case S::missing_covariance:
        return Status::missing_covariance;
    case S::spacing_limit:
        return Status::spacing_limit;
    case S::gap:
        return first ? Status::gap_primary : Status::gap_secondary;
    case S::outside_product:
    case S::outside_usable_window:
    case S::outside_validity:
        return first ? Status::missing_primary : Status::missing_secondary;
    default:
        return Status::invalid_sample;
    }
}

/// @brief Process one normalized cell with independently clipped state and covariance axes.
/// @param ledger Shared original brackets.
/// @param stencil Optional synchronized orbital anchors.
/// @param k Index of this cell's lower time edge.
/// @param radius Combined hard-body radius in meters.
/// @param options Physical and numerical settings.
/// @param[in,out] s Segment with finalized coverage and optional numerical evidence.
/// @return One integration or coverage outcome.
Status cell(const trajectory::Ledger& ledger, const std::array<Anchors, 2>& stencil, std::size_t k,
            double radius, const Options& options, Segment& s) {
    const auto& first = ledger.tracks()[0];
    const auto& second = ledger.tracks()[1];
    const auto& a = first.arcs[k];
    const auto& b = second.arcs[k];
    s.geometry_status = {a.status, b.status};
    s.covariance_status = {a.covariance_status, b.covariance_status};
    // Preserve a usable source's dimension diagnostic even when the other track has a gap.
    const auto mismatch = [&](const trajectory::Arc& arc) {
        if (arc.covariance_status != trajectory::Status::available) return false;
        const bool full = options.transport != Transport::position_only;
        return std::ranges::any_of(arc.covariance.samples, [full](const auto& matrix) {
            return std::holds_alternative<Covariance6>(matrix) != full;
        });
    };
    s.covariance_mismatch = {mismatch(a), mismatch(b)};
    for (const auto& pair : {s.geometry_status, s.covariance_status}) {
        if (pair[0] != trajectory::Status::available) {
            const auto fault = unavailable(pair[0], true);
            if (fault == Status::missing_primary &&
                unavailable(pair[1], false) == Status::missing_secondary)
                return Status::missing_both;
            return fault;
        }
        if (pair[1] != trajectory::Status::available) return unavailable(pair[1], false);
    }
    const auto frame = ledger.request().frame == io::Frame::eme2000 ? encounter::Frame::eme2000
                                                                    : encounter::Frame::gcrf;
    if (options.orbital) {
        if (s.covariance_mismatch[0] || s.covariance_mismatch[1])
            return Status::missing_velocity_covariance;
        const auto i = stencil[0].right[k], j = stencil[1].right[k];
        if (!i || !j) return Status::unsupported_interpolation;
        return analyze({first.id, frame, stencil[0].knots}, i, {second.id, frame, stencil[1].knots},
                       j, radius, options, s);
    }
    const auto ma = bracket(a, false), mb = bracket(b, false);
    const auto ca = bracket(a, true), cb = bracket(b, true);
    const auto x = step({first.id, frame, ma}, 1, s, a.profile),
               y = step({second.id, frame, mb}, 1, s, b.profile);
    const auto u = step({first.id, frame, ca}, 1, s), v = step({second.id, frame, cb}, 1, s);
    return integrate_sampled({x, u}, {y, v}, radius, options, s);
}
} // namespace

std::expected<Report, Error> evaluate(Track primary, Track secondary, TcaWindow window,
                                      double radius_m, encounter::Independent, Options options) {
    return analyze_window(primary, secondary, window, radius_m, options);
}
std::expected<Report, Error> evaluate(Track primary, Track secondary, double radius_m,
                                      encounter::Independent independent, Options options) {
    if (!ordered(primary) || !ordered(secondary)) return std::unexpected(Error::invalid_track);
    const auto start = std::max(primary.samples.front().epoch, secondary.samples.front().epoch);
    const auto stop = std::min(primary.samples.back().epoch, secondary.samples.back().epoch);
    auto window = TcaWindow::between(start, stop);
    if (!window || start == stop) return std::unexpected(Error::invalid_track);
    return evaluate(primary, secondary, *window, radius_m, independent, options);
}
std::expected<Report, Error> evaluate(const trajectory::Ledger& ledger, double radius_m,
                                      encounter::Independent, Options options) {
    if (ledger.tracks().size() != 2) return std::unexpected(Error::invalid_pair);
    if (!valid(radius_m, options) || options.max_spacing != ledger.request().max_spacing)
        return std::unexpected(Error::invalid_options);
    const auto edges = ledger.edges();
    if (edges.size() < 2) return std::unexpected(Error::invalid_track);
    if (edges.size() - 1 > options.max_intervals) return std::unexpected(Error::interval_limit);
    Report result{};
    result.identity = ledger.identity();
    result.primary = ledger.tracks()[0].id;
    result.secondary = ledger.tracks()[1].id;
    result.transport = options.transport;
    result.radius_m = radius_m;
    result.segments.reserve(edges.size() - 1);
    std::array<Anchors, 2> stencil;
    if (options.orbital)
        for (unsigned i = 0; i < 2; ++i)
            stencil[i] = anchors(ledger.tracks()[i]);
    for (std::size_t i = 0; i + 1 < edges.size(); ++i) {
        auto& segment = result.segments.emplace_back();
        segment.begin = edges[i];
        segment.end = edges[i + 1];
        segment.status = cell(ledger, stencil, i, radius_m, options, segment);
    }
    for (const auto& track : ledger.tracks()) {
        for (const auto& edge : track.transitions) {
            if (edge.epoch <= edges.front() || edge.epoch >= edges.back()) continue;
            const auto pos = std::ranges::lower_bound(edges, edge.epoch);
            const auto index = static_cast<std::size_t>(pos - edges.begin());
            result.segments[index].joins.push_back(edge);
            result.transitions.push_back(edge);
        }
    }
    return aggregate(std::move(result), options);
}
std::expected<Report, Error> evaluate(const io::Oem& primary, const io::Oem& secondary,
                                      io::OffsetTable offsets, double radius_m,
                                      encounter::Independent independent, Options options,
                                      std::uint64_t primary_id, std::uint64_t secondary_id) {
    if (primary.object_id.empty() || secondary.object_id.empty() ||
        primary.object_id == secondary.object_id || !primary_id || !secondary_id ||
        primary_id == secondary_id)
        return std::unexpected(Error::invalid_pair);
    if (!valid(radius_m, options)) return std::unexpected(Error::invalid_options);
    if (primary.segments.empty() || secondary.segments.empty())
        return std::unexpected(Error::invalid_track);
    const auto frame = primary.segments.front().frame;
    if (frame != io::Frame::eme2000 && frame != io::Frame::gcrf)
        return std::unexpected(Error::invalid_frame);
    trajectory::Request request{};
    request.max_spacing = options.max_spacing;
    request.max_intervals = options.max_intervals;
    request.frame = frame;
    for (const auto* product : {&primary, &secondary}) {
        for (const auto& segment : product->segments) {
            if (segment.frame != frame) return std::unexpected(Error::invalid_frame);
            for (const auto& c : segment.covariances)
                if (c.frame != frame) return std::unexpected(Error::invalid_frame);
        }
        const auto& first = product->segments.front();
        const auto& last = product->segments.back();
        const auto lo = io::resolve(first.usable_start.value_or(first.start), offsets);
        const auto hi = io::resolve(last.usable_stop.value_or(last.stop), offsets);
        if (!lo || !hi) return std::unexpected(Error::invalid_utc);
        request.begin = product == &primary ? *lo : std::max(request.begin, *lo);
        request.end = product == &primary ? *hi : std::min(request.end, *hi);
    }
    if (request.begin >= request.end) return std::unexpected(Error::invalid_track);
    const std::array sources{trajectory::Source{primary, primary_id, 1},
                             trajectory::Source{secondary, secondary_id, 1}};
    auto ledger = trajectory::normalize(sources, offsets, request);
    if (!ledger) {
        using E = trajectory::Error;
        if (ledger.error() == E::invalid_epoch) return std::unexpected(Error::invalid_utc);
        if (ledger.error() == E::interval_limit) return std::unexpected(Error::interval_limit);
        if (ledger.error() == E::unsupported_environment)
            return std::unexpected(Error::numerical_range);
        return std::unexpected(Error::invalid_track);
    }
    return evaluate(*ledger, radius_m, independent, options);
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
