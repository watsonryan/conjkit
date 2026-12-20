/**
 * @file simulation.cpp
 * @brief Adaptive from-epoch joint orbit propagation and continuous brute-force contact studies.
 * @author Watson
 */
#include <conjkit/simulation.hpp>

#include "sdmc_search.hpp"

namespace conjkit::simulation {
namespace {
using sdmc::detail::difference;
using sdmc::detail::dot;
using sdmc::detail::norm;
using sdmc::detail::point;
using sdmc::detail::Point;
using sdmc::detail::Search;

/// @brief Check all dimensional, sign and finiteness requirements for the force model.
/// @param mu Central gravitational parameter.
/// @param model Force settings.
/// @return True when both objects and every configured environment are admissible.
bool valid(double mu, const Model& model) noexcept {
    const auto& air = model.atmosphere;
    if (!(mu > 0 && std::isfinite(mu) && model.reference_radius_m > 0 &&
          std::isfinite(model.reference_radius_m) && std::isfinite(model.j2) &&
          std::isfinite(model.j3) && std::isfinite(model.j4) && air.density_kg_m3 >= 0 &&
          std::isfinite(air.density_kg_m3) && air.scale_height_m > 0 &&
          std::isfinite(air.scale_height_m) && std::isfinite(air.reference_height_m) &&
          std::isfinite(air.rotation_rad_s) && std::isfinite(norm(model.sun_m)) &&
          std::isfinite(norm(model.sun_velocity_mps))))
        return false;
    for (const auto& s : model.spacecraft)
        if (!(s.drag_area_m2_kg >= 0 && std::isfinite(s.drag_area_m2_kg) && s.radiation_mps2 >= 0 &&
              std::isfinite(s.radiation_mps2) && (!s.radiation_mps2 || norm(model.sun_m) > 0)))
            return false;
    for (const auto& body : model.bodies)
        if (!(body.mu_m3_s2 >= 0 && std::isfinite(body.mu_m3_s2) && body.orbit_mu_m3_s2 >= 0 &&
              std::isfinite(body.orbit_mu_m3_s2) && std::isfinite(norm(body.position_m)) &&
              std::isfinite(norm(body.velocity_mps)) &&
              (!body.mu_m3_s2 || norm(body.position_m) > 0)))
            return false;
    return true;
}

/// @brief Require finite local errors and positive work and time limits.
/// @param q Requested integration controls.
/// @return True if integration can proceed.
bool valid(Integrator q) noexcept {
    return q.max_steps && q.maximum_step_s > 0 && std::isfinite(q.maximum_step_s) &&
           q.position_tolerance_m > 0 && std::isfinite(q.position_tolerance_m) &&
           q.velocity_tolerance_mps > 0 && std::isfinite(q.velocity_tolerance_mps) &&
           q.relative_tolerance >= 0 && std::isfinite(q.relative_tolerance);
}

/// @brief Check inputs to a propagation at elapsed time zero.
/// @param initial Supplied SI states.
/// @return True for finite components and nonzero radii.
bool valid(const Pair& initial) noexcept {
    for (const auto& s : initial)
        if (!(std::isnormal(norm(s.position_m)) && std::isfinite(norm(s.velocity_mps))))
            return false;
    return true;
}

/// @brief Check common statistical and trajectory controls.
/// @param study Frozen input plan.
/// @return Success or first invalid parameter.
std::expected<void, Error> validate(const Study& study) noexcept {
    auto ok = sdmc::detail::check(study.ensemble, study.options);
    if (!ok) return ok;
    if (!valid(study.ensemble.window.mu_m3_s2, study.model) || !valid(study.integrator) ||
        !valid(study.ensemble.nominal))
        return std::unexpected(Error::invalid_input);
    if (study.ensemble.trials >
        std::numeric_limits<std::uint64_t>::max() / study.integrator.max_steps)
        return std::unexpected(Error::work_limit);
    return {};
}

/// @brief Evaluate motion of an auxiliary body at constant velocity.
/// @param position Epoch position.
/// @param velocity Constant velocity.
/// @param time Signed time from the epoch.
/// @return Position at the requested time.
Vec3 drift(Vec3 position, const Vec3& velocity, double time) noexcept {
    for (unsigned i = 0; i < 3; ++i)
        position[i] = std::fma(time, velocity[i], position[i]);
    return position;
}

/// @brief Apply the third-body differential gravitational acceleration.
/// @param a Total acceleration, updated in place.
/// @param r Vehicle position relative to the central body.
/// @param body Gravitational parameter and motion of source.
/// @param time Elapsed seconds.
/// @return Success or an ephemeris or singularity error.
std::expected<void, Error> perturb(Vec3& a, const Vec3& r, const Body& body, double time) noexcept {
    Vec3 b{};
    if (body.orbit_mu_m3_s2) {
        const auto at = orbital_sampling::propagate({body.position_m, body.velocity_mps},
                                                    body.orbit_mu_m3_s2, time);
        if (!at) return std::unexpected(at.error());
        b = at->position_m;
    } else
        b = drift(body.position_m, body.velocity_mps, time);
    const double R = norm(b), d = norm(difference(b, r));
    if (!std::isnormal(R) || !std::isnormal(d)) return std::unexpected(Error::numerical_range);
    // Evaluate (1 - (d/R)^3) without cancellation for distant sources.
    const double delta = ((2 * dot(b, r) - dot(r, r)) / (R + d)) / R;
    const double ratio = delta * (3 - delta * (3 - delta));
    const double scale = ((body.mu_m3_s2 / d) / d) / d;
    for (unsigned i = 0; i < 3; ++i)
        a[i] += scale * std::fma(ratio, b[i], -r[i]);
    return {};
}

/// @brief Evaluate central and zonal gravity, drag, third-body tides and radiation pressure.
/// @param state Position and velocity at this stage.
/// @param mu Central gravitational parameter.
/// @param time Elapsed time from the sampling epoch.
/// @param model Physical inputs.
/// @param object Index of the object's force coefficients.
/// @return Inertial acceleration or a typed failure.
std::expected<Vec3, Error> force(const CartesianState& state, double mu, double time,
                                 const Model& model, unsigned object) noexcept {
    const auto& [r, v] = state;
    const double radius = norm(r);
    if (!std::isnormal(radius) || !std::isfinite(norm(v)))
        return std::unexpected(Error::numerical_range);
    const double gravity = (mu / radius) / radius, s = r[2] / radius, s2 = s * s;
    const double q = model.reference_radius_m / radius;
    double radial = -1., axial = 0.;
    auto zonal = [&](unsigned n, double coefficient, double legendre, double derivative) {
        radial += coefficient * ((n + 1) * legendre + s * derivative);
        axial -= coefficient * derivative;
    };
    if (model.j2) zonal(2, model.j2 * q * q, .5 * (3 * s2 - 1), 3 * s);
    if (model.j3) zonal(3, model.j3 * q * q * q, .5 * s * (5 * s2 - 3), .5 * (15 * s2 - 3));
    if (model.j4)
        zonal(4, model.j4 * q * q * q * q, .125 * ((35 * s2 - 30) * s2 + 3),
              .5 * s * (35 * s2 - 15));
    Vec3 a{};
    for (unsigned i = 0; i < 3; ++i)
        a[i] = gravity * (radial * (r[i] / radius) + (i == 2 ? axial : 0.));
    const auto& craft = model.spacecraft[object];
    const auto& air = model.atmosphere;
    if (craft.drag_area_m2_kg && air.density_kg_m3) {
        const Vec3 relative{v[0] + air.rotation_rad_s * r[1], v[1] - air.rotation_rad_s * r[0],
                            v[2]};
        const double exponent =
            (air.reference_height_m - (radius - model.reference_radius_m)) / air.scale_height_m;
        const double density = air.density_kg_m3 * std::exp(exponent);
        const double drag = .5 * craft.drag_area_m2_kg * density * norm(relative);
        for (unsigned i = 0; i < 3; ++i)
            a[i] -= drag * relative[i];
    }
    for (const auto& body : model.bodies)
        if (body.mu_m3_s2) {
            auto ok = perturb(a, r, body, time);
            if (!ok) return std::unexpected(ok.error());
        }
    if (craft.radiation_mps2) {
        const Vec3 ray = difference(r, drift(model.sun_m, model.sun_velocity_mps, time));
        const double distance = norm(ray);
        if (!std::isnormal(distance)) return std::unexpected(Error::numerical_range);
        const double scale = astronomical_unit_m / distance;
        for (unsigned i = 0; i < 3; ++i)
            a[i] += craft.radiation_mps2 * scale * scale * (ray[i] / distance);
    }
    if (!std::isfinite(norm(a))) return std::unexpected(Error::numerical_range);
    return a;
}

/// @brief Evaluate the phase-space time derivative for both objects.
/// @param state SI positions and velocities.
/// @param time Elapsed seconds.
/// @param mu Central gravitational parameter.
/// @param model Physical inputs.
/// @return Velocities and accelerations or first invalid force.
std::expected<Pair, Error> rhs(const Pair& state, double time, double mu,
                               const Model& model) noexcept {
    Pair result{};
    for (unsigned k = 0; k < 2; ++k) {
        auto a = force(state[k], mu, time, model, k);
        if (!a) return std::unexpected(a.error());
        result[k] = {state[k].velocity_mps, *a};
    }
    return result;
}

/// @brief Access a Cartesian position or velocity component by flat index.
/// @param state Inertial state or time derivative.
/// @param i Zero-based component index.
/// @return Reference to the scalar component.
decltype(auto) component(auto& state, unsigned i) noexcept {
    return (i < 3 ? state.position_m : state.velocity_mps)[i % 3];
}

/// @brief Advance both states by a scaled phase increment.
/// @param state Starting state.
/// @param delta Increment or stage derivative.
/// @param scale Multiplier of the supplied increment.
/// @return Advanced Cartesian states.
Pair add(Pair state, const Pair& delta, double scale = 1.) noexcept {
    for (unsigned k = 0; k < 2; ++k)
        for (unsigned i = 0; i < 6; ++i) {
            auto& x = component(state[k], i);
            x = std::fma(scale, component(delta[k], i), x);
        }
    return state;
}

/// @brief One classical Runge-Kutta increment.
/// @param state States at the step's left endpoint.
/// @param first Time derivatives at that endpoint.
/// @param t Start time.
/// @param h Signed step.
/// @param mu Central gravitational parameter.
/// @param model Physical inputs.
/// @return Increment before adding the initial state, or a force evaluation error.
std::expected<Pair, Error> increment(const Pair& state, const Pair& first, double t, double h,
                                     double mu, const Model& model) noexcept {
    auto second = rhs(add(state, first, h * .5), t + h * .5, mu, model);
    if (!second) return std::unexpected(second.error());
    auto third = rhs(add(state, *second, h * .5), t + h * .5, mu, model);
    if (!third) return std::unexpected(third.error());
    auto fourth = rhs(add(state, *third, h), t + h, mu, model);
    if (!fourth) return std::unexpected(fourth.error());
    Pair delta{};
    for (unsigned k = 0; k < 2; ++k)
        for (unsigned i = 0; i < 6; ++i)
            component(delta[k], i) =
                (h / 6) * (component(first[k], i) + component((*fourth)[k], i) +
                           2 * (component((*second)[k], i) + component((*third)[k], i)));
    return delta;
}

/// @brief A quintic Hermite segment using Cartesian endpoint positions, velocities and
/// accelerations.
struct Dense {
    Pair initial;                                  ///< States at the start of the accepted step.
    double start;                                  ///< Elapsed start time.
    double h;                                      ///< Signed step in seconds.
    std::array<std::array<Vec3, 6>, 2> controls{}; ///< Degree-five Bernstein displacements.
    double jerk{};                                 ///< Relative jerk bound on the dense trajectory.
    double bound{}; ///< Upper bound on relative acceleration along this interpolant.

    /// @brief Form the control polygon using local displacements to retain short-step precision.
    /// @param state Initial states.
    /// @param delta Integrated phase increment.
    /// @param first Initial derivatives.
    /// @param last Final derivatives.
    /// @param time Initial elapsed time.
    /// @param step Signed duration.
    Dense(const Pair& state, const Pair& delta, const Pair& first, const Pair& last, double time,
          double step) noexcept
        : initial(state), start(time), h(step) {
        for (unsigned k = 0; k < 2; ++k)
            for (unsigned i = 0; i < 3; ++i) {
                auto& c = controls[k];
                c[1][i] = h * first[k].position_m[i] / 5;
                c[2][i] = 2 * c[1][i] + h * h * first[k].velocity_mps[i] / 20;
                c[5][i] = delta[k].position_m[i];
                const double tangent = h * last[k].position_m[i] / 5;
                c[4][i] = c[5][i] - tangent;
                c[3][i] = c[5][i] - 2 * tangent + h * h * last[k].velocity_mps[i] / 20;
            }
        Vec3 prior{};
        for (unsigned j = 0; j < 4; ++j) {
            Vec3 a{};
            for (unsigned i = 0; i < 3; ++i) {
                const auto d = [&](unsigned k) {
                    return controls[k][j + 2][i] - 2 * controls[k][j + 1][i] + controls[k][j][i];
                };
                a[i] = 20 * (d(1) - d(0)) / h / h;
            }
            bound = std::max(bound, norm(a));
            if (j) jerk = std::max(jerk, 3 * norm(difference(a, prior)) / std::abs(h));
            prior = a;
        }
    }

    /// @brief Evaluate position and velocity by de Casteljau subdivision.
    /// @param t Requested elapsed time.
    /// @return States on the quintic segment.
    Pair at(double t) const noexcept {
        Pair value = initial;
        const double u = (t - start) / h;
        for (unsigned k = 0; k < 2; ++k) {
            auto c = controls[k];
            for (unsigned n = 5; n > 1; --n)
                for (unsigned j = 0; j < n; ++j)
                    for (unsigned i = 0; i < 3; ++i)
                        c[j][i] = std::lerp(c[j][i], c[j + 1][i], u);
            for (unsigned i = 0; i < 3; ++i) {
                value[k].position_m[i] += std::lerp(c[0][i], c[1][i], u);
                value[k].velocity_mps[i] = 5 * (c[1][i] - c[0][i]) / h;
            }
        }
        return value;
    }
};

/// @brief Local error allowance for one component.
/// @param i Phase-space component.
/// @param x Initial value.
/// @param y Final value.
/// @param control Integrator settings.
/// @return Absolute plus relative error allowance.
double allowance(unsigned i, double x, double y, const Integrator& control) noexcept {
    return (i < 3 ? control.position_tolerance_m : control.velocity_tolerance_mps) +
           control.relative_tolerance * std::max(std::abs(x), std::abs(y));
}

/// @brief Integrate a coast or search interval, using Richardson extrapolation after step doubling.
/// @param out Current pair and cumulative work counters.
/// @param begin Initial elapsed time.
/// @param end Target elapsed time.
/// @param mu Central gravitational parameter.
/// @param model Physical settings.
/// @param q Local step controls.
/// @param search Optional contact search over accepted segments.
/// @return Success or first numerical, work or search error.
std::expected<void, Error> advance(Propagation& out, double begin, double end, double mu,
                                   const Model& model, Integrator q, Search* search) noexcept {
    if (begin == end) return {};
    auto first = rhs(out.state, begin, mu, model);
    if (!first) return std::unexpected(first.error());
    double t = begin;
    double size = q.maximum_step_s;
    while (t != end) {
        if (out.accepted + out.rejected >= q.max_steps) return std::unexpected(Error::work_limit);
        const double target = std::abs(end - t) <= size ? end : t + std::copysign(size, end - t);
        const double h = target - t, mid = std::midpoint(t, target);
        if (mid == t || mid == target || !std::isnormal(h))
            return std::unexpected(Error::no_convergence);
        auto full = increment(out.state, *first, t, h, mu, model);
        if (!full) return std::unexpected(full.error());
        auto left = increment(out.state, *first, t, .5 * h, mu, model);
        if (!left) return std::unexpected(left.error());
        const Pair middle = add(out.state, *left);
        auto slope = rhs(middle, mid, mu, model);
        if (!slope) return std::unexpected(slope.error());
        auto right = increment(middle, *slope, mid, .5 * h, mu, model);
        if (!right) return std::unexpected(right.error());
        const Pair halves = add(*left, *right);
        const Pair correction = add(halves, *full, -1.);
        const Pair delta = add(halves, correction, 1. / 15);
        const Pair next = add(out.state, delta);
        auto last = rhs(next, target, mu, model);
        if (!last) return std::unexpected(last.error());
        const Dense path(out.state, delta, *first, *last, t, h);
        const Pair center = path.at(mid);
        double ratio = 0.;
        for (unsigned k = 0; k < 2; ++k)
            for (unsigned i = 0; i < 6; ++i) {
                const double scale =
                    allowance(i, component(out.state[k], i), component(next[k], i), q);
                const double truncation = std::abs(component(correction[k], i)) / 15;
                const double interpolation =
                    std::abs(component(center[k], i) - component(middle[k], i));
                if (!std::isfinite(interpolation) || !std::isfinite(truncation) ||
                    !std::isnormal(scale))
                    return std::unexpected(Error::numerical_range);
                ratio = std::max(ratio, std::max(truncation, interpolation) / scale);
            }
        const double multiplier = ratio > 0 ? std::clamp(.9 * std::pow(ratio, -.2), .2, 4.) : 4.;
        size = std::min(q.maximum_step_s, std::abs(h) * multiplier);
        if (ratio > 1) {
            ++out.rejected;
            continue;
        }
        if (search) {
            const auto a = point(out.state, t), b = point(next, target);
            if (!a || !b) return std::unexpected(Error::numerical_range);
            auto at = [&](double time) { return point(path.at(time), time); };
            auto bound = [&](const Point&, const Point&) {
                return sdmc::detail::Derivatives{path.bound, 0., 0., path.jerk};
            };
            auto status = search->scan(*a, *b, at, bound);
            if (!status) return status;
        }
        t = target;
        out.state = next;
        first = last;
        ++out.accepted;
    }
    return {};
}

/// @brief Apply the observation window to a deterministic pair.
/// @param initial States at the ensemble epoch.
/// @param plan Validated physical and numerical settings.
/// @param stats Optional shared timing bins.
/// @return Complete trial or first investigation failure.
std::expected<Trial, Error> observe(const Pair& initial, const Study& plan,
                                    sdmc::Statistics* stats) noexcept {
    const auto& w = plan.ensemble.window;
    Propagation path{initial};
    auto coast = advance(path, 0., w.begin_s, w.mu_m3_s2, plan.model, plan.integrator, nullptr);
    if (!coast) return std::unexpected(coast.error());
    auto left = point(path.state, w.begin_s);
    if (!left) return std::unexpected(left.error());
    Search search(initial, *left, w, plan.options, stats);
    auto region =
        advance(path, w.begin_s, w.end_s, w.mu_m3_s2, plan.model, plan.integrator, &search);
    if (!region) return std::unexpected(region.error());
    search.result.accepted = path.accepted;
    search.result.rejected = path.rejected;
    return search.finish();
}

/// @brief Draw one pair and perform the full propagation and contact search.
/// @param study Prevalidated plan.
/// @param index Global trial index.
/// @param stats Optional time histogram.
/// @return Complete deterministic trial or a typed error.
std::expected<Trial, Error> compute(const Study& study, std::uint64_t index,
                                    sdmc::Statistics* stats) noexcept {
    auto pair = orbital_sampling::draw(study.ensemble, index);
    if (!pair) return std::unexpected(pair.error());
    return observe(*pair, study, stats);
}

/// @brief Validate and execute one complete worker range.
/// @param study Frozen plan.
/// @param first Starting index.
/// @param count Trial count.
/// @param limit Range ceiling.
/// @return Complete worker result or a typed error.
std::expected<Shard, Failure> worker(const Study& study, std::uint64_t first, std::uint64_t count,
                                     std::uint64_t limit) noexcept {
    if (auto ok = validate(study); !ok) return std::unexpected(Failure{ok.error(), {}});
    return sdmc::detail::execute(study, first, count, limit,
                                 [&](auto i, auto* stats) { return compute(study, i, stats); });
}
} // namespace

std::expected<Vec3, Error> acceleration(const CartesianState& state, double mu_m3_s2,
                                        double elapsed_s, const Model& model,
                                        unsigned object) noexcept {
    if (!valid(mu_m3_s2, model) || !std::isfinite(elapsed_s) || object >= 2)
        return std::unexpected(Error::invalid_input);
    return force(state, mu_m3_s2, elapsed_s, model, object);
}

std::expected<Propagation, Error> propagate(const Pair& initial, double mu_m3_s2, double elapsed_s,
                                            const Model& model, Integrator integrator) noexcept {
    if (!valid(mu_m3_s2, model) || !std::isfinite(elapsed_s) || !valid(integrator) ||
        !valid(initial))
        return std::unexpected(Error::invalid_input);
    Propagation out{initial};
    auto ok = advance(out, 0., elapsed_s, mu_m3_s2, model, integrator, nullptr);
    if (!ok) return std::unexpected(ok.error());
    return out;
}

std::expected<Trial, Error> evaluate(const Pair& initial, const Window& window, const Model& model,
                                     Integrator integrator, sdmc::Options options) noexcept {
    Study plan{{initial, {}, window, 0, 1, .95}, model, integrator, options};
    if (auto ok = validate(plan); !ok) return std::unexpected(ok.error());
    return observe(initial, plan, nullptr);
}

std::expected<Trial, Error> trial(const Study& study, std::uint64_t index) noexcept {
    if (auto ok = validate(study); !ok) return std::unexpected(ok.error());
    return compute(study, index, nullptr);
}

std::expected<Shard, Failure> sample(const Study& study, std::uint64_t first,
                                     std::uint64_t count) noexcept {
    return worker(study, first, count, sampling::max_shard_trials);
}

std::expected<Estimate, Failure> aggregate(const Study& study,
                                           std::span<const Shard> shards) noexcept {
    if (auto ok = validate(study); !ok) return std::unexpected(Failure{ok.error(), {}});
    return sdmc::detail::reduce(study, shards, [&](const Shard& part) {
        const auto max = part.counts.trials * study.integrator.max_steps;
        return part.study.model == study.model && part.study.integrator == study.integrator &&
               part.statistics.accepted <= max &&
               part.statistics.rejected <= max - part.statistics.accepted;
    });
}

std::expected<Estimate, Failure> run(const Study& study) noexcept {
    auto shard = worker(study, 0, study.ensemble.trials, sampling::max_trials);
    if (!shard) return std::unexpected(shard.error());
    return sdmc::detail::summarize(*shard);
}
} // namespace conjkit::simulation
