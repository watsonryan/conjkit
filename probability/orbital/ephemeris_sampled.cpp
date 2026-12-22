/**
 * @file ephemeris_sampled.cpp
 * @brief Interpolate sampled means and integrate position-only or full-state covariance models.
 * @author Watson
 */
#include "ephemeris_interval.hpp"
#include "ephemeris_support.hpp"
#include "ephemeris_covariance.hpp"
#include "ephemeris_positivity.hpp"
#include <conjkit/uncertainty.hpp>

#include <cmath>
#include <utility>
#include <variant>

namespace conjkit::ephemeris_pc::detail {
CartesianState Step::mean(double u, Vec3 origin) const noexcept {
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

rates::Flow Supports::interpolate(double f, Vec3 origin) const noexcept {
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

Step step(Track track, std::size_t i, const Segment& s, Profile profile) noexcept {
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

namespace {
/// @brief Materialize a marginal at one full-state source knot.
/// @param sample Source knot with position and velocity covariances.
/// @return Cartesian state and marginal blocks.
rates::Gaussian distribution(const Sample& sample) noexcept {
    return {sample.state, *sample.position_m2, sample.velocity->cross_m2ps,
            sample.velocity->marginal_m2ps2};
}
} // namespace

std::optional<Status> covariance_issue(const Step& a, const Step& b, Transport transport,
                                       Segment& s, bool orbital) {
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

namespace {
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
                                   {0., duration}, HardBodyRadius{radius}, options.integration);
    if (!result) {
        s.fault = result.error();
        return Status::rate_failure;
    }
    s.history = std::move(*result);
    return Status::integrated;
}
} // namespace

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
                                   {0., duration}, HardBodyRadius{radius}, options.integration);
    if (!result) {
        s.fault = result.error();
        return Status::rate_failure;
    }
    s.history = std::move(*result);
    return Status::integrated;
}
} // namespace conjkit::ephemeris_pc::detail
