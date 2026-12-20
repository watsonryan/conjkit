/**
 * @file sdmc.cpp
 * @brief Rectilinear, Kepler and equinoctial continuous encounter studies.
 * @author Watson
 */
#include <conjkit/sdmc.hpp>

#include "../../core/symmetric_eigen.hpp"
#include "../orbital/hall_orbit.hpp"
#include "sdmc_search.hpp"

namespace conjkit::sdmc {
namespace {
using namespace detail;

/// @brief Check dynamics and common study parameters.
/// @param study Frozen plan.
/// @return Success or plan failure.
std::expected<void, Error> validate(const Study& study) noexcept {
    if (study.dynamics != Dynamics::rectilinear && study.dynamics != Dynamics::position_only &&
        study.dynamics != Dynamics::two_body && study.dynamics != Dynamics::alternate)
        return std::unexpected(Error::invalid_input);
    for (const auto& mean : study.elements)
        if (mean) {
            if ((study.dynamics != Dynamics::two_body && study.dynamics != Dynamics::alternate) ||
                (mean->pole != 1 && mean->pole != -1))
                return std::unexpected(Error::invalid_input);
            for (auto x : mean->values)
                if (!std::isfinite(x)) return std::unexpected(Error::invalid_input);
            if (!(mean->values[0] > 0 && std::hypot(mean->values[1], mean->values[2]) < 1))
                return std::unexpected(Error::unsupported_orbit);
        }
    return check(study.ensemble, study.options);
}

/// @brief Resolve a linear encounter using the constrained projection on the velocity direction.
/// @param initial Cartesian states at elapsed time zero.
/// @param w Search interval and contact threshold.
/// @param bins Number of time bins.
/// @param stats Optional output for timing statistics.
/// @return Closed-form first entry and minimum or a numerical failure.
std::expected<Trial, Error> linear(const Pair& initial, const Window& w, unsigned bins,
                                   Statistics* stats) noexcept {
    const auto r = difference(initial[1].position_m, initial[0].position_m);
    const auto v = difference(initial[1].velocity_mps, initial[0].velocity_mps);
    const double speed = norm(v);
    if (!std::isfinite(norm(r)) || !std::isfinite(speed))
        return std::unexpected(Error::invalid_input);
    Vec3 direction{};
    if (speed > 0)
        for (unsigned i = 0; i < 3; ++i)
            direction[i] = v[i] / speed;
    const double t =
        speed > 0 ? std::clamp(-dot(r, direction) / speed, w.begin_s, w.end_s) : w.begin_s;
    Vec3 closest{}, start{};
    Trial out{initial, initial, t};
    out.intervals = 1;
    for (unsigned i = 0; i < 3; ++i) {
        closest[i] = std::fma(t, v[i], r[i]);
        start[i] = std::fma(w.begin_s, v[i], r[i]);
        for (auto& state : out.closest) {
            state.position_m[i] = std::fma(t, state.velocity_mps[i], state.position_m[i]);
            if (!std::isfinite(state.position_m[i])) return std::unexpected(Error::numerical_range);
        }
    }
    const double d = norm(closest), d0 = norm(start);
    if (!std::isfinite(d) || !std::isfinite(d0)) return std::unexpected(Error::numerical_range);
    out.distance_m = d;
    if (d - w.guard_m > w.radius_m) return out;
    if (d + w.guard_m > w.radius_m) return std::unexpected(Error::unresolved_contact);
    out.initial_overlap = d0 <= w.radius_m;
    double t0 = w.begin_s;
    if (!out.initial_overlap) {
        if (!speed) return std::unexpected(Error::numerical_range);
        // Solve backward from the constrained minimum. Rationalize the smaller root
        // when the interval ends on the inward leg of the trajectory.
        const double along = std::min(0., dot(closest, direction));
        const double gap = std::sqrt(w.radius_m - d) * std::sqrt(w.radius_m + d);
        const double displacement = gap == 0 ? 0. : gap * (gap / (std::hypot(gap, along) - along));
        if (!std::isfinite(displacement)) return std::unexpected(Error::numerical_range);
        t0 = std::clamp(t - displacement / speed, w.begin_s, t);
    }
    record(out, stats, w, bins, t0);
    return out;
}

/// @brief Bound a near-contact state independently with a short Cartesian expansion.
/// @param initial Exact binary64 epoch states for this draw.
/// @param p Kepler evaluation, replaced only when the local bound improves it.
/// @param window Original physical limits, including user-supplied separation uncertainty.
/// @param acceleration Sum of the two pericenter acceleration bounds.
/// @param rate Maximum pericenter escape speed divided by pericenter radius.
/// @param global_guard Anomaly solver separation allowance at this time.
void refine(const Pair& initial, Point& p, const Window& window, double acceleration, double rate,
            double global_guard) noexcept {
    // For a = -mu r/|r|^3 the first two spatial derivative norms are bounded by
    // 2g/q and 24g/q^2, where q is pericenter and g = mu/q^2. Therefore
    // |d²a/dt²| <= 24g (v_escape/q)^2 + 2g²/q <= 25g rate².
    constexpr double eps = std::numeric_limits<double>::epsilon();
    const double t = p.time, h = std::abs(t);
    const double scaled = rate * h;
    if (!(scaled < .01)) return;
    double dv = 25 * acceleration * scaled * scaled * h / 6;
    double dr = dv * h / 4;
    if (!(window.guard_m + dr < global_guard)) return;
    Pair state = initial;
    for (auto& [r, v] : state) {
        const double length = norm(r);
        const double gravity = (window.mu_m3_s2 / length) / length;
        const double k = gravity / length, radial = 3 * (dot(r, v) / length) / length;
        // Account separately for the final rounded position and the smaller
        // displacement polynomial. The latter includes cancellation in the jerk.
        const double speed = norm(v);
        const double scale = speed + h * gravity * (1 + 4 * scaled);
        dr += eps * (8 * length + 128 * h * scale);
        dv += 128 * eps * scale;
        for (unsigned j = 0; j < 3; ++j) {
            const double a = -k * r[j], jerk = k * std::fma(radial, r[j], -v[j]);
            r[j] = std::fma(t, std::fma(t / 2, std::fma(t / 3, jerk, a), v[j]), r[j]);
            v[j] = std::fma(t, std::fma(t / 2, jerk, a), v[j]);
        }
    }
    const double guard = window.guard_m + dr;
    if (!(guard < global_guard)) return;
    auto local = point(state, t);
    if (!local) return;
    local->guard = guard;
    local->slope_error =
        dr * local->speed + dv * (local->distance + dr) + 8 * eps * local->speed * local->distance;
    if (std::isfinite(local->slope_error)) p = *local;
}

/// @brief Resolve elliptic motion using one of two independent Kepler solves.
/// @param initial Inertial states at the sampling epoch.
/// @param w Window and physical limits.
/// @param mode Selected solver.
/// @param options Time tolerance and histogram settings.
/// @param stats Optional shared timing statistics.
/// @return Complete deterministic trial or first propagation or search error.
std::expected<Trial, Error> kepler(const Pair& initial, Window w, Dynamics mode, Options options,
                                   Statistics* stats) noexcept {
    const auto mu = w.mu_m3_s2;
    const Window physical = w;
    std::array<hall::detail::Elements, 2> elements;
    double epoch_guard = physical.guard_m, phase_growth = 0.;
    double acc = 0., tidal = 0., max_rate = 0.;
    bool circular = true;
    for (unsigned k = 0; k < 2; ++k) {
        const auto& [p, v] = initial[k];
        const double r = norm(p);
        if (!(r > 0) || !std::isfinite(r) || !std::isfinite(norm(v)))
            return std::unexpected(Error::unsupported_orbit);
        const double inverse = 2. / r - dot(v, v) / mu;
        if (!(inverse > 0) || !std::isnormal(inverse))
            return std::unexpected(Error::unsupported_orbit);
        const double axis = 1. / inverse, speed = std::sqrt(mu * inverse);
        if (!std::isnormal(speed)) return std::unexpected(Error::numerical_range);
        const double gap = 1 - std::hypot(1 - r / axis, (dot(p, v) / axis) / speed);
        if (!(gap > 128 * std::numeric_limits<double>::epsilon()))
            return std::unexpected(Error::unsupported_orbit);
        const double peri = axis * gap;
        if (!std::isnormal(peri)) return std::unexpected(Error::numerical_range);
        const double gravity = (mu / peri) / peri;
        acc += gravity;
        tidal = std::max(tidal, 2 * gravity / peri);
        max_rate = std::max(max_rate, std::sqrt(2 * mu / peri) / peri);
        circular &= gap == 1.;
        const double base = (512 * std::numeric_limits<double>::epsilon() * axis) / (gap * gap);
        epoch_guard += base;
        phase_growth += base * (speed / axis);
        if (mode == Dynamics::alternate) {
            auto orbit = hall::detail::elements(initial[k], mu);
            if (!orbit) return std::unexpected(Error::unsupported_orbit);
            elements[k] = *orbit;
        }
    }
    // Use the window maximum for pruning. Anomaly error at a particular
    // evaluation grows only with the phase traversed from the input epoch.
    auto allowance = [&](double t) { return std::fma(phase_growth, std::abs(t), epoch_guard); };
    w.guard_m = allowance(std::max(std::abs(w.begin_s), std::abs(w.end_s)));
    if (!std::isfinite(acc) || !std::isfinite(tidal) || !std::isfinite(w.guard_m))
        return std::unexpected(Error::numerical_range);
    auto at = [&](double t) -> std::expected<Point, Error> {
        Pair state{};
        for (unsigned k = 0; k < 2; ++k) {
            if (mode == Dynamics::alternate) {
                auto value = hall::detail::cartesian(elements[k], t, mu);
                if (!value) return std::unexpected(Error::no_convergence);
                for (unsigned j = 0; j < 3; ++j) {
                    state[k].position_m[j] = value->state[j];
                    state[k].velocity_mps[j] = value->state[j + 3];
                }
            } else {
                auto value = orbital_sampling::propagate(initial[k], mu, t);
                if (!value) return std::unexpected(value.error());
                state[k] = *value;
            }
        }
        auto value = point(state, t);
        if (value) {
            value->guard = allowance(t);
            if (std::abs(value->distance - w.radius_m) <= 2 * value->guard)
                refine(initial, *value, physical, acc, max_rate, value->guard);
        }
        return value;
    };
    const auto left = at(w.begin_s);
    if (!left) return std::unexpected(left.error());
    Search search(initial, *left, w, options, stats);
    if (w.begin_s == w.end_s) return search.finish();
    if (circular && norm(initial[0].position_m) == norm(initial[1].position_m) &&
        hall::detail::cross(initial[0].position_m, initial[0].velocity_mps) ==
            hall::detail::cross(initial[1].position_m, initial[1].velocity_mps))
        return search.finish();
    const auto right = at(w.end_s);
    if (!right) return std::unexpected(right.error());
    auto bound = [&](const Point& a, const Point& b) {
        // For positions of radius >= q the inverse-square field difference is
        // bounded by (2 mu/q^3) times separation. Bound maximum separation
        // by the larger endpoint plus the relative acceleration chord error.
        const double h = b.time - a.time;
        const double ratio = tidal * h * h / 8;
        const double acceleration =
            ratio >= 1 ? acc
                       : std::min(acc, tidal * std::max(a.distance, b.distance) / (1 - ratio));
        // The inverse-square Jacobian has spectral norm <= 2 mu/q^3.
        // Its difference over separation d is bounded by 9 mu d/q^4
        // using the radial scaling and the difference of radial projectors.
        return Derivatives{acceleration, tidal, 4.5 * tidal * max_rate};
    };
    auto status = search.scan(*left, *right, at, bound);
    if (!status) return std::unexpected(status.error());
    return search.finish();
}

/// @brief Draw and resolve a global trial.
/// @param study Validated plan.
/// @param index Zero-based global trial number.
/// @param stats Optional time statistics sink.
/// @return Complete trial or a typed failure.
std::expected<Trial, Error> compute(const Study& study, std::uint64_t index,
                                    Statistics* stats) noexcept {
    auto draw = orbital_sampling::draw(study.ensemble, index);
    if (!draw) return std::unexpected(draw.error());
    const auto mode = study.dynamics;
    if (mode == Dynamics::position_only || mode == Dynamics::rectilinear)
        return linear(*draw, study.ensemble.window, study.options.bins, stats);
    for (unsigned k = 0; k < 2; ++k)
        if (const auto& mean = study.elements[k]) {
            hall::detail::Elements orbit{mean->values, mean->pole};
            auto& state = (*draw)[k];
            std::array<double, 6> residual{};
            for (unsigned j = 0; j < 6; ++j) {
                const double delta = (j < 3 ? state.position_m : state.velocity_mps)[j % 3];
                const auto sum = encounter::detail::two_sum(mean->values[j], delta);
                if (!std::isfinite(sum.hi) || !std::isfinite(sum.lo))
                    return std::unexpected(Error::numerical_range);
                orbit.values[j] = sum.hi;
                residual[j] = sum.lo;
            }
            auto value = hall::detail::cartesian(orbit, 0., study.ensemble.window.mu_m3_s2);
            if (!value) return std::unexpected(Error::unsupported_orbit);
            // Apply the differential only to the roundoff residual. The finite
            // displacement has already gone through the full nonlinear map.
            for (unsigned j = 0; j < 6; ++j) {
                double correction = 0.;
                for (unsigned i = 0; i < 6; ++i)
                    correction = std::fma(value->jacobian[j][i], residual[i], correction);
                const double component = value->state[j] + correction;
                if (!std::isfinite(component)) return std::unexpected(Error::numerical_range);
                (j < 3 ? state.position_m : state.velocity_mps)[j % 3] = component;
            }
        }
    return kepler(*draw, study.ensemble.window, mode, study.options, stats);
}

/// @brief Remove velocity perturbations before drawing a position-only trial.
/// @param study Original plan.
/// @return Plan for the distribution transform with unused rows zeroed.
Study prepared(Study study) noexcept {
    if (study.dynamics == Dynamics::position_only)
        for (unsigned i : {3u, 4u, 5u, 9u, 10u, 11u})
            study.ensemble.factor[i] = {};
    for (unsigned k = 0; k < 2; ++k)
        if (study.elements[k]) study.ensemble.nominal[k] = {};
    return study;
}

/// @brief Apply common validation before executing a fixed range.
/// @param study Worker plan.
/// @param first First trial.
/// @param count Range size.
/// @param limit Applicable work budget.
/// @return Completed range or failure.
std::expected<Shard, Failure> worker(const Study& study, std::uint64_t first, std::uint64_t count,
                                     std::uint64_t limit) noexcept {
    if (auto ok = validate(study); !ok) return std::unexpected(Failure{ok.error(), {}});
    auto plan = prepared(study);
    return execute(study, first, count, limit,
                   [&](auto i, auto* stats) { return compute(plan, i, stats); });
}
} // namespace

std::expected<Matrix, Error> joint_factor(const Matrix6& primary, const Matrix6& secondary,
                                          const Matrix6& cross) noexcept {
    Matrix full{};
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j) {
            full[i][j] = primary[i][j];
            full[6 + i][6 + j] = secondary[i][j];
            full[i][6 + j] = full[6 + j][i] = cross[i][j];
        }
    return orbital_sampling::cholesky(full);
}

namespace {
/// @brief Prepare an object's element mean and differential at the common epoch.
/// @param[in,out] study Sampling plan with Cartesian mean states.
/// @param body Object index in the plan.
/// @return Cartesian-to-element Jacobian or the unresolved orbit or matrix.
std::expected<Matrix6, Error> element_map(Study& study, unsigned body) noexcept {
    if (study.elements[body]) return std::unexpected(Error::invalid_input);
    const auto mu = study.ensemble.window.mu_m3_s2;
    const auto& state = study.ensemble.nominal[body];
    const double radius = norm(state.position_m);
    if (!std::isnormal(radius) || !(2. / radius > dot(state.velocity_mps, state.velocity_mps) / mu))
        return std::unexpected(Error::unsupported_orbit);
    const auto mean = hall::detail::orbit_elements(state, mu);
    if (!mean) return std::unexpected(Error::unsupported_orbit);
    const auto forward = hall::detail::cartesian(*mean, 0., mu);
    if (!forward) return std::unexpected(Error::no_convergence);
    const auto inverse = hall::detail::inverse(forward->jacobian);
    if (!inverse) return std::unexpected(Error::numerical_range);
    study.elements[body] = Elements{mean->values, mean->pole};
    return *inverse;
}

/// @brief Isolate deterministic coordinates before forming a singular element covariance.
/// @param[in,out] jac Cartesian-to-element Jacobian, reduced to the active column span.
/// @param source Cartesian covariance with one or more exactly zero rows.
/// @return Orthogonal row transformation applied to the Jacobian.
encounter::detail::Matrix<6> reduce_active(encounter::detail::Matrix<6>& jac,
                                           const Matrix6& source) noexcept {
    using namespace encounter::detail;
    encounter::detail::Matrix<6> rotation{};
    for (unsigned i = 0; i < 6; ++i)
        rotation[i][i] = 1.;
    if (std::ranges::find(source, std::array<double, 6>{}) == source.end()) return rotation;
    unsigned lead = 0;
    for (unsigned j = 0; j < 6; ++j) {
        if (source[j] == std::array<double, 6>{}) continue;
        for (unsigned i = lead + 1; i < 6; ++i) {
            if (jac[i][j].hi == 0.) continue;
            const double scale = std::max(std::abs(jac[lead][j].hi), std::abs(jac[i][j].hi));
            const auto x = jac[lead][j] / scale, y = jac[i][j] / scale;
            const auto norm = root(x * x + y * y);
            const auto c = x / norm, s = y / norm;
            for (auto* m : {&jac, &rotation})
                for (unsigned k = 0; k < 6; ++k) {
                    const auto a = (*m)[lead][k], b = (*m)[i][k];
                    (*m)[lead][k] = c * a + s * b;
                    (*m)[i][k] = c * b - s * a;
                }
            jac[i][j] = 0.;
        }
        ++lead;
    }
    return rotation;
}

/// @brief Resolve each object's signed eigenvalues after the full congruence J P Jᵀ.
/// @param jac Cartesian-to-element Jacobian.
/// @param source Symmetric state covariance in SI units.
/// @return Element variances and axes or an input or numerical error.
std::expected<encounter::detail::Spectrum<6>, Error>
element_spectrum(const Matrix6& jac, const Matrix6& source) noexcept {
    using encounter::detail::Wide;
    encounter::detail::Matrix<6> map{}, left{}, result{};
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j) {
            if (!std::isfinite(source[i][j]) || source[i][j] != source[j][i])
                return std::unexpected(Error::covariance);
            map[i][j] = jac[i][j];
        }
    const auto rotation = reduce_active(map, source);
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j)
            for (unsigned k = 0; k < 6; ++k)
                left[i][j] = left[i][j] + map[i][k] * source[k][j];
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j <= i; ++j) {
            Wide value{};
            for (unsigned k = 0; k < 6; ++k)
                value = value + left[i][k] * map[j][k];
            result[i][j] = result[j][i] = value;
        }
    auto basis = encounter::detail::symmetric_eigen(result);
    if (!basis) return std::unexpected(Error::numerical_range);
    for (auto& axis : basis->axes) {
        const auto row = axis;
        for (unsigned j = 0; j < 6; ++j) {
            Wide entry{};
            for (unsigned k = 0; k < 6; ++k)
                entry = entry + rotation[k][j] * row[k];
            axis[j] = entry.hi;
        }
    }
    return *basis;
}
} // namespace

std::expected<Study, Error> prepare_kepler(Study study, const std::array<Matrix6, 2>& covariance,
                                           KeplerAudit& audit,
                                           pc::CovariancePolicy policy) noexcept {
    using enum pc::CovariancePolicy;
    audit = KeplerAudit{policy};
    if (auto status = validate(study); !status) return std::unexpected(status.error());
    if ((study.dynamics != Dynamics::two_body && study.dynamics != Dynamics::alternate) ||
        (policy != cara && policy != strict) || study.ensemble.factor != Matrix{} ||
        study.elements[0] || study.elements[1])
        return std::unexpected(Error::invalid_input);
    for (unsigned body = 0; body < 2; ++body) {
        const auto jac = element_map(study, body);
        if (!jac) return std::unexpected(jac.error());
        const auto eigen = element_spectrum(*jac, covariance[body]);
        if (!eigen) return std::unexpected(eigen.error());
        auto& object = audit.objects[body];
        object.original_eigenvalues = object.adjusted_eigenvalues = eigen->values;
        object.evaluated = true;
        if (policy == strict && eigen->values.front() <= 0.)
            return std::unexpected(Error::covariance);
        for (unsigned j = 0; j < 6; ++j) {
            auto& variance = object.adjusted_eigenvalues[j];
            if (variance < 0.) {
                variance = 0.;
                ++object.clipped;
            }
            const double sigma = std::sqrt(variance);
            for (unsigned i = 0; i < 6; ++i)
                study.ensemble.factor[6 * body + i][6 * body + j] = eigen->axes[j][i] * sigma;
        }
    }
    return study;
}

std::expected<Study, Error> equinoctial(Study study, std::array<bool, 2> change) noexcept {
    if (auto status = validate(study); !status) return std::unexpected(status.error());
    if (study.dynamics != Dynamics::two_body && study.dynamics != Dynamics::alternate)
        return std::unexpected(Error::invalid_input);
    const auto factor = study.ensemble.factor;
    for (unsigned k = 0; k < 2; ++k)
        if (change[k]) {
            const auto inverse = element_map(study, k);
            if (!inverse) return std::unexpected(inverse.error());
            for (unsigned i = 0; i < 6; ++i)
                for (unsigned j = 0; j < 12; ++j) {
                    double value = 0.;
                    for (unsigned l = 0; l < 6; ++l)
                        value = std::fma((*inverse)[i][l], factor[6 * k + l][j], value);
                    if (!std::isfinite(value)) return std::unexpected(Error::numerical_range);
                    study.ensemble.factor[6 * k + i][j] = value;
                }
        }
    return study;
}

std::expected<Binomial, sampling::Error> limits(sampling::Counts counts,
                                                double confidence) noexcept {
    const auto report = sampling::fixed(counts, confidence);
    if (!report) return std::unexpected(report.error());
    return Binomial{report->fraction,
                    report->marginal,
                    {report->central.lower, report->central.upper, confidence}};
}

std::expected<Binomial, sampling::Error> sigma_limits(sampling::Counts counts,
                                                      double sigma) noexcept {
    if (!(sigma > 0) || !std::isfinite(sigma))
        return std::unexpected(sampling::Error::invalid_input);
    const double c = std::erf(sigma / std::numbers::sqrt2);
    if (!(c > 0 && c < 1)) return std::unexpected(sampling::Error::numerical_range);
    return limits(counts, c);
}

std::expected<Design, sampling::Error> plan_trials(double probability, double relative_target,
                                                   double confidence, std::uint64_t cap) noexcept {
    if (!(probability > 0 && probability <= 1 && relative_target > 0 &&
          std::isfinite(relative_target) && confidence > 0 && confidence < 1 && cap))
        return std::unexpected(sampling::Error::invalid_input);
    if (cap > sampling::max_trials) return std::unexpected(sampling::Error::work_limit);
    // Start at the normal approximation and increase until both exact interval endpoints fit.
    double lo = 0., hi = 12.;
    for (unsigned i = 0; i < 64; ++i) {
        const double z = std::midpoint(lo, hi);
        if (std::erf(z / std::numbers::sqrt2) < confidence)
            lo = z;
        else
            hi = z;
    }
    // Evaluate the prospective count in log space to avoid inf * 0 on
    // zero nominal variance and on extremely small requested probabilities.
    const double proposal = probability == 1.
                                ? 1.
                                : std::exp(std::log1p(-probability) - std::log(probability) +
                                           2 * (std::log(hi) - std::log(relative_target)));
    auto n =
        static_cast<std::uint64_t>(std::clamp(std::ceil(proposal), 1., static_cast<double>(cap)));
    for (;;) {
        const auto hits = static_cast<std::uint64_t>(std::round(n * probability));
        auto interval = central({n, hits}, confidence);
        if (!interval) return std::unexpected(interval.error());
        const bool passed = hits && achieved(*interval, probability, relative_target);
        if (passed || n == cap) return Design{n, *interval, passed};
        n = std::min(cap, n + (n + 9) / 10);
    }
}

std::expected<Trial, Error> evaluate(const Pair& initial, const Window& window, Dynamics dynamics,
                                     double time_tolerance_s) noexcept {
    Study plan{{initial, {}, window, 0, 1, .95}, dynamics, {time_tolerance_s}};
    if (auto ok = validate(plan); !ok) return std::unexpected(ok.error());
    if (dynamics == Dynamics::position_only || dynamics == Dynamics::rectilinear)
        return linear(initial, window, 1, nullptr);
    return kepler(initial, window, dynamics, plan.options, nullptr);
}

std::expected<Trial, Error> trial(const Study& study, std::uint64_t index) noexcept {
    if (auto ok = validate(study); !ok) return std::unexpected(ok.error());
    return compute(prepared(study), index, nullptr);
}

std::expected<Shard, Failure> sample(const Study& study, std::uint64_t first,
                                     std::uint64_t count) noexcept {
    return worker(study, first, count, sampling::max_shard_trials);
}

std::expected<Estimate, Failure> aggregate(const Study& study,
                                           std::span<const Shard> shards) noexcept {
    if (auto ok = validate(study); !ok) return std::unexpected(Failure{ok.error(), {}});
    return reduce(study, shards, [&](const Shard& part) {
        return part.study.dynamics == study.dynamics && part.study.elements == study.elements &&
               !part.statistics.accepted && !part.statistics.rejected;
    });
}

std::expected<Estimate, Failure> run(const Study& study) noexcept {
    auto shard = worker(study, 0, study.ensemble.trials, sampling::max_trials);
    if (!shard) return std::unexpected(shard.error());
    return summarize(*shard);
}
} // namespace conjkit::sdmc
