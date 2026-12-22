/**
 * @file pair_probability.hpp
 * @brief Interpolate Cartesian covariance and integrate local Pc for pair and fleet screens.
 * @author Watson
 */
#pragma once
#include "pair_stencil.hpp"
#include "reasons.hpp"
#include <conjkit/pair_screen.hpp>
#include <conjkit/encounter.hpp>
#include <conjkit/methods.hpp>
#include <algorithm>
#include <cmath>
#include <optional>

namespace conjkit::pair_screen::detail {
/// @brief Require positive finite dimensions and a screen enclosing the known hard bodies.
/// @param request Screening threshold and optional individual radii.
/// @return True if the radii can be used for both screening and local estimates.
inline bool valid_radii(const Request& request) noexcept {
    const double screen = request.sphere.radius_m;
    if (!(screen > 0.) || !std::isfinite(screen)) return false;
    for (const auto r : {request.primary, request.secondary})
        if (r && !(r->meters > 0. && r->meters <= screen)) return false;
    return !request.primary || !request.secondary ||
           request.primary->meters + request.secondary->meters <= screen;
}

/// @brief Permit exact zero pivots only on paths with a method that handles them.
/// @param request Selected plane estimators and policy.
/// @return True when a named CARA method will condition the projected covariance.
inline bool accepts_semidefinite(const Request& request) noexcept {
    return request.covariance_policy == pc::CovariancePolicy::cara &&
           ((request.method && *request.method != Method::disk) ||
            std::ranges::any_of(request.methods, [](Method m) { return m != Method::disk; }));
}

/// @brief Interpolate the inertial position covariance after validating both source matrices.
/// @param id Archive identifier for the covariance consistency check.
/// @param arc Source slab containing the corrected epoch.
/// @param offset_ns Signed offset in nanoseconds from the TCA bracket midpoint.
/// @param[in,out] body Object with inertial basis and axes already set.
/// @param[out] output Optional Cartesian covariance with the dimensions supported at this time.
/// @param semidefinite Allow exact zero pivots before the named method's projection.
/// @return The cause of a failure, or Reason::none on success.
inline Reason covariance(std::uint64_t id, const trajectory::Arc& arc, double offset_ns,
                         encounter::Object& body, CartesianCovariance* output = nullptr,
                         bool semidefinite = false) {
    if (arc.covariance_status != trajectory::Status::available)
        return reason(arc.covariance_status);
    const auto& cov = arc.covariance;
    const auto begin = delta_ns(body.epoch, cov.begin), end = delta_ns(body.epoch, cov.end);
    if (offset_ns < begin || offset_ns > end) return Reason::outside_window;
    const auto& [a, b] = cov.samples;
    const std::array full{std::get_if<Covariance6>(&a), std::get_if<Covariance6>(&b)};
    const std::array positions{position_block(a), position_block(b)};
    const trajectory::Boundary identity{body.epoch, trajectory::BoundaryKind::smooth, arc.frame};
    for (unsigned i = 0; i < 2; ++i) {
        // A positive position block alone cannot establish validity of a supplied 6×6 matrix.
        if (full[i] &&
            !trajectory::assess_transition(id, identity, *full[i], *full[i]).compatible())
            return Reason::invalid_covariance;
        body.covariance_m2 = positions[i];
        if (!encounter::inertial_covariance(body, semidefinite)) return Reason::invalid_covariance;
    }
    const auto time = Wide{delta_ns(cov.begin, body.epoch)} + offset_ns;
    const double u = (time / static_cast<double>(elapsed(cov.begin, cov.end))).hi;
    if (!(u >= 0. && u <= 1.)) return Reason::outside_window;
    const auto interpolate = [u](auto left, const auto& right) {
        for (unsigned i = 0; i < left.size(); ++i)
            for (unsigned j = 0; j < left.size(); ++j)
                left[i][j] = std::lerp(left[i][j], right[i][j], u);
        return left;
    };
    body.covariance_m2 = interpolate(positions[0], positions[1]);
    if (output) {
        // Test the physical epoch. A rounded interpolation weight can equal an endpoint.
        if (offset_ns == begin || offset_ns == end)
            *output = offset_ns == begin ? a : b;
        else if (full[0] && full[1])
            *output = interpolate(*full[0], *full[1]);
        else
            *output = body.covariance_m2;
    }
    return Reason::none;
}

/// @brief Preserve each estimator's outcome independently of the other results.
/// @param row One record from the ordered comparison.
/// @param[out] pc_value Destination for a successful probability.
/// @param[out] audit Covariance used by the selected integration method.
/// @param[out] details Optional comparison row for numerical diagnostics.
/// @return Reason::none, or why the calculation did not produce an estimate.
inline Reason extract(const methods::Record& row, std::optional<CollisionProbability>& pc_value,
                      std::optional<pc::CovarianceAudit>& audit, Estimate* details = nullptr) {
    if (!row.outcome) {
        const auto& error = row.outcome.error();
        if (const auto* e = std::get_if<pc::Error>(&error)) return reason(*e);
        if (const auto* e = std::get_if<pc::FosterError>(&error)) return reason(*e);
        return Reason::invalid_method;
    }
    const auto record = [&](const auto& value, bool fallback) {
        pc_value = CollisionProbability{value.probability};
        if (details) {
            details->evaluations = value.evaluations;
            details->refinement_delta = value.refinement_delta;
            details->adaptive_fallback = fallback;
        }
    };
    if (const auto* projected = row.covariance_audit()) audit = *projected;
    std::visit(
        [&](const auto& value) {
            if constexpr (requires {
                              value.probability;
                              value.evaluations;
                          })
                record(value, false);
            else if constexpr (requires {
                                   value.estimate.probability;
                                   value.fallback;
                               })
                record(value.estimate, value.fallback);
        },
        *row.outcome);
    return pc_value ? Reason::none : Reason::invalid_method;
}

/// @brief Evaluate one eligible method on its validated encounter plane.
/// @param plane Projected relative state and covariance.
/// @param radius Combined radius of both objects.
/// @param method Local Pc estimator.
/// @param policy Requested covariance handling for the named methods.
/// @param[out] value Probability on success.
/// @param[out] audit Evidence of any covariance adjustment.
/// @param[out] details Optional comparison row for numerical diagnostics.
/// @return Reason::none on success or the integration failure.
inline Reason integrate(const pc::Plane& plane, HardBodyRadius radius, Method method,
                        pc::CovariancePolicy policy, std::optional<CollisionProbability>& value,
                        std::optional<pc::CovarianceAudit>& audit, Estimate* details = nullptr) {
    std::array<methods::Request, 1> plan{};
    auto& entry = plan.front();
    entry.method = registered(method);
    switch (method) {
    case Method::elrod:
        entry.options = pc::ElrodOptions{.covariance_policy = policy};
        break;
    case Method::foster:
        entry.options = methods::FosterSettings{.covariance_policy = policy};
        break;
    case Method::principal_circle:
        entry.options = pc::PrincipalOptions{.covariance_policy = policy};
        break;
    case Method::disk:
        break;
    }
    std::array<methods::Record, 1> rows{};
    if (!methods::evaluate(plane, radius, plan, {1, 0}, rows)) return Reason::invalid_method;
    return extract(rows.front(), value, audit, details);
}

} // namespace conjkit::pair_screen::detail
