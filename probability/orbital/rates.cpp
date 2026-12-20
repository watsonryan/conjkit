/**
 * @file rates.cpp
 * @brief Instantaneous entry rates, analytical time reduction and count interpretation.
 * @author Watson
 */
#include "hall_surface.hpp"
#include "rates_field.hpp"
#include "rates_math.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <numeric>

namespace conjkit::rates {
/// @brief Validate time and angular controls together with the interpretation.
bool valid(Options options) noexcept {
    const auto& surface = options.surface;
    return std::isfinite(options.max_step_s) && options.max_step_s > 0 &&
           detail::tolerances(options.relative_tolerance, options.absolute_tolerance) &&
           detail::tolerances(surface.relative_tolerance, surface.absolute_tolerance) &&
           std::has_single_bit(surface.max_order) && surface.max_order >= 8 &&
           surface.max_order <= 128 && options.max_refinements &&
           options.max_refinements <= Options::refinement_limit && options.peak_iterations <= 24 &&
           options.max_samples <= 1'000'001 && interpret(0., options.probability).has_value();
}

/// @brief Preserve the raw count even when it contradicts a single-entry assumption.
std::expected<Evidence, Error> interpret(double nc, Probability interpretation) noexcept {
    if (!std::isfinite(nc) || nc < 0) return std::unexpected(Error::invalid_input);
    Evidence result{nc, std::min(1., nc), interpretation, std::nullopt};
    switch (interpretation) {
    case Probability::count_only:
        break;
    case Probability::single_entry:
        if (nc <= 1) result.pc = nc;
        break;
    case Probability::poisson:
        result.pc = -std::expm1(-nc);
        break;
    default:
        return std::unexpected(Error::invalid_input);
    }
    return result;
}

/// @brief Condition the supplied velocity distribution and integrate inward flux.
std::expected<Rate, Error> instantaneous(Gaussian state, double radius_m,
                                         Surface surface) noexcept {
    Work work;
    Remediation diagnostics{};
    return detail::measure(state, radius_m, surface, work, Conditioning::strict, diagnostics);
}

/// @brief Integrate the ephemeris field over the sphere and preserve radial limit counts.
std::expected<Rate, Error> instantaneous_orbital(const Gaussian& state, double radius_m,
                                                 Surface surface, Conditioning policy,
                                                 Remediation& diagnostics) noexcept {
    Work work;
    return detail::measure(state, radius_m, surface, work, policy, diagnostics);
}

std::expected<Rate, Error> detail::measure(Gaussian state, double radius_m, Surface surface,
                                           Work& work, Conditioning policy,
                                           Remediation& diagnostics) noexcept {
    const auto flow = condition_orbital(state, radius_m, policy, diagnostics);
    if (!flow) return std::unexpected(flow.error());
    const auto field = prepare(*flow, radius_m, nullptr);
    if (!field) return std::unexpected(field.error());
    const auto result = angular(*field, surface, std::numeric_limits<std::size_t>::max(), &work);
    diagnostics.nonpositive_directions += field->nonpositive;
    diagnostics.negative_directions += field->negative;
    if (!result) return std::unexpected(result.error());
    return result->diagnostic;
}

/// @brief Approximate the time integral with the local quadratic exponent about epoch zero.
std::expected<Approximation, Error> hall_2d(Arc arc, double radius_m, Surface surface,
                                            Probability probability) noexcept {
    const auto flow = condition(arc.epoch);
    if (!flow) return std::unexpected(flow.error());
    const auto field = detail::prepare(*flow, radius_m, &arc);
    if (!field) return std::unexpected(field.error());
    const auto result = detail::angular(*field, surface, std::numeric_limits<std::size_t>::max());
    if (!result) return std::unexpected(result.error());
    const auto& rate = result->diagnostic;
    const auto evidence = interpret(rate.per_s, probability);
    if (!evidence) return std::unexpected(evidence.error());
    const double mean = result->moments[1] / rate.per_s;
    const double variance = std::fma(-mean, mean, result->moments[2] / rate.per_s);
    if (!(variance > 0) || !std::isfinite(variance)) return std::unexpected(Error::numerical_range);
    return Approximation{*evidence,  mean,      std::sqrt(variance), rate.refinement_delta,
                         rate.order, rate.nodes};
}

/// @brief Integrate the three-time density model with two positive-weight angular rules.
std::expected<detail::Reduced, Error> detail::reduce(const std::array<Gaussian, 3>& triple,
                                                     double step_s, double radius_m,
                                                     Surface options, Conditioning policy,
                                                     Remediation& diagnostics) noexcept {
    std::array<Field, 3> fields{};
    for (int i = 0; i < 3; ++i) {
        auto flow = condition_orbital(triple[i], radius_m, policy, diagnostics);
        if (!flow) return std::unexpected(flow.error());
        const auto field = prepare(*flow, radius_m, nullptr, true);
        if (!field) return std::unexpected(field.error());
        fields[i] = *field;
    }
    auto& peak = fields[1];
    peak.earlier = &fields[0];
    peak.later = &fields[2];
    peak.spacing = step_s;
    // Differentiate P(t)r(t) by the product rule. A direct difference of the
    // product also contains cubic and quartic terms of the local interpolant.
    const auto precision = [&](int i) {
        return product(transpose(fields[i].sphere), fields[i].sphere);
    };
    const auto p0 = precision(1), p1 = precision(0), p2 = precision(2);
    const auto d1 = add(triple[0].mean.position_m, -1., triple[1].mean.position_m);
    const auto d2 = add(triple[2].mean.position_m, -1., triple[1].mean.position_m);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const double a = (p2[i][j] - p1[i][j]) * .5;
            const double b = std::midpoint(p1[i][j], p2[i][j]) - p0[i][j];
            const double x = (d2[j] - d1[j]) * .5;
            const double y = std::midpoint(d1[j], d2[j]);
            peak.odd[i] += 2 * (a * y + b * x) / radius_m;
            peak.even[i] += 2 * b * y / radius_m;
        }
    const auto integral = angular(peak, options, std::numeric_limits<std::size_t>::max());
    if (!integral) return std::unexpected(integral.error());
    const auto& rate = integral->diagnostic;
    const double mean = integral->moments[1] / rate.per_s;
    const double variance = std::fma(-mean, mean, integral->moments[2] / rate.per_s);
    if (!(variance > 0) || !std::isfinite(variance)) return std::unexpected(Error::numerical_range);

    const auto cubature = lebedev(peak);
    if (!cubature) return std::unexpected(cubature.error());
    const auto evidence = interpret(rate.per_s, Probability::count_only);
    if (!evidence) return std::unexpected(evidence.error());
    diagnostics.nonpositive_directions += peak.nonpositive;
    diagnostics.negative_directions += peak.negative;
    return detail::Reduced{
        {*evidence, mean, std::sqrt(variance), rate.refinement_delta, rate.order, rate.nodes + 50},
        *cubature};
}
} // namespace conjkit::rates
