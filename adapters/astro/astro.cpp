/**
 * @file astro.cpp
 * @brief Propagate each sampled orbit to a common TAI grid.
 * @author Watson
 */
#include <conjkit/astro.hpp>

#include <ode/drivers.hpp>
#include <ode/tableaus/rkf78.hpp>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <utility>

namespace conjkit::astro {
namespace {
namespace af = astroforces::core;
namespace mc = trajectory_mc;
namespace tr = trajectory;
/// @brief Position in meters followed by velocity in meters per second.
using State = std::array<double, 6>;

/// @brief Reject nonfinite states, orientations and accelerations.
/// @param values Components in the order supplied by the caller.
/// @return Whether every component is finite.
bool finite(const auto& values) {
    return std::ranges::all_of(values, [](double x) { return std::isfinite(x); });
}

/// @brief Check an orientation before passing it to a body-fixed force model.
/// @param m Inertial-to-body direction cosine matrix, stored by row.
/// @return Whether the row dot products and determinant agree with a rotation within 1e-10.
bool rotation(const std::array<double, 9>& m) {
    constexpr double tolerance = 1e-10;
    if (!finite(m)) return false;
    for (std::size_t i = 0; i < 9; i += 3) {
        for (std::size_t j = 0; j <= i; j += 3) {
            const double dot = m[i] * m[j] + m[i + 1] * m[j + 1] + m[i + 2] * m[j + 2];
            if (!(std::abs(dot - (i == j ? 1. : 0.)) <= tolerance)) return false;
        }
    }
    const double determinant = m[0] * (m[4] * m[8] - m[5] * m[7]) -
                               m[1] * (m[3] * m[8] - m[5] * m[6]) +
                               m[2] * (m[3] * m[7] - m[4] * m[6]);
    return std::abs(determinant - 1.) <= tolerance;
}

/// @brief Subtract ordered nanosecond counts without overflowing the signed representation.
/// @param first Earlier TAI instant.
/// @param last Later TAI instant.
/// @return Elapsed nanoseconds.
std::uint64_t gap(Instant first, Instant last) {
    return static_cast<std::uint64_t>(last.tai_ns) - static_cast<std::uint64_t>(first.tai_ns);
}

/// @brief Reject inconsistent frames or spacing before calling either sampler.
/// @param plan Fixed configuration shared by all draws.
/// @return Whether the common output domain is usable.
bool valid(const Plan& plan) {
    const auto frame = plan.objects.front().frame;
    if (!plan.utc || plan.epochs.size() < 2 || plan.max_spacing.count() <= 0 ||
        (frame != ReferenceFrame::gcrf && frame != ReferenceFrame::eme2000))
        return false;
    for (const auto& object : plan.objects) {
        if (object.frame != frame || !object.sample || !object.bounds.derivative_m) return false;
    }
    for (std::size_t i = 1; i < plan.epochs.size(); ++i) {
        const auto a = plan.epochs[i - 1], b = plan.epochs[i];
        if (a >= b || gap(a, b) > static_cast<std::uint64_t>(plan.max_spacing.count()))
            return false;
    }
    return true;
}

/// @brief Decode an SI state vector without transforming its inertial axes.
/// @param y Solver state.
/// @return Paired Cartesian position and velocity.
CartesianState unpack(const State& y) {
    return {{y[0], y[1], y[2]}, {y[3], y[4], y[5]}};
}

/// @brief Integrate a signed interval with a local clock to preserve fine output spacing.
/// @details A failed stage aborts the draw immediately. The step budget spans all intervals.
/// @param sample Realized vehicle, forces and orientation.
/// @param utc Time mapping for each RK stage.
/// @param[in,out] options Integration limits and remaining step budget.
/// @param start Epoch of the incoming state.
/// @param stop Requested output epoch, possibly earlier than start.
/// @param[in,out] y Cartesian state updated only on reaching stop.
void advance(const Realization& sample, const Utc& utc, ode::IntegratorOptions& options,
             Instant start, Instant stop, State& y) {
    if (start == stop) return;
    const double dt = stop > start ? static_cast<double>(gap(start, stop)) * 1e-9
                                   : -static_cast<double>(gap(stop, start)) * 1e-9;
    const auto rhs = [&](double t, const State& stage, State& rate) {
        const auto epoch = utc(start, t);
        if (!epoch || !std::isfinite(epoch->utc_seconds) || !finite(stage))
            throw mc::Error::source_failure;
        const auto dcm = sample.attitude(*epoch, unpack(stage));
        if (!rotation(dcm)) throw mc::Error::source_failure;
        const af::StateVector state{*epoch,
                                    {stage[0], stage[1], stage[2]},
                                    {stage[3], stage[4], stage[5]},
                                    af::Frame::ECI,
                                    dcm};
        const auto forces = sample.forces->evaluate({state, &sample.vehicle});
        const auto& a = forces.total_acceleration_mps2;
        rate = {stage[3], stage[4], stage[5], a.x, a.y, a.z};
        const bool failed = std::ranges::any_of(forces.contributions, [](const auto& term) {
            const auto& acceleration = term.acceleration_mps2;
            return term.status != af::Status::Ok ||
                   !finite(Vec3{acceleration.x, acceleration.y, acceleration.z});
        });
        if (failed || forces.status != af::Status::Ok || forces.contributions.empty() ||
            !finite(rate))
            throw mc::Error::source_failure;
    };
    const auto result = ode::integrate_adaptive<ode::TableauRKF78>(rhs, 0., y, dt, options);
    if (result.status != ode::IntegratorStatus::Success || result.t != dt || !finite(result.y))
        throw mc::Error::source_failure;
    options.max_steps -= result.stats.attempted_steps;
    y = result.y;
}

/// @brief Start both integration directions at the sampled orbit determination state.
/// @param plan Integration and grid controls.
/// @param object Fixed identity, epoch and sampler.
/// @param draw Shared random variables for both objects.
/// @return All requested samples in chronological order.
tr::NativeProduct propagate(const Plan& plan, const Object& object, const mc::Draw& draw) {
    const auto sample = object.sample(draw);
    const auto& [r, v] = sample.state;
    if (!sample.forces || !sample.attitude || !finite(r) || !finite(v) ||
        !(sample.vehicle.mass_kg > 0) || !std::isfinite(sample.vehicle.mass_kg))
        throw mc::Error::source_failure;

    ode::IntegratorOptions options;
    options.rtol = plan.solver.rtol;
    options.atol = plan.solver.atol;
    options.h_max = plan.solver.max_step_s;
    options.max_steps = plan.solver.max_steps;
    tr::NativeProduct product;
    product.object_id = object.name;
    auto& segment = product.segments.emplace_back();
    segment.frame = object.frame;
    segment.profile = tr::Profile::cubic;
    segment.samples.reserve(plan.epochs.size());
    for (const auto epoch : plan.epochs)
        segment.samples.push_back({epoch, {}});
    const auto first =
        std::ranges::lower_bound(segment.samples, object.epoch, {}, &tr::NativeSample::epoch);
    const auto sweep = [&](auto it, auto end) {
        State y{r[0], r[1], r[2], v[0], v[1], v[2]};
        auto start = object.epoch;
        for (; it != end; ++it) {
            advance(sample, plan.utc, options, start, it->epoch, y);
            it->state = unpack(y);
            start = it->epoch;
        }
    };
    sweep(first, segment.samples.end());
    sweep(std::make_reverse_iterator(first), segment.samples.rend());
    return product;
}

/// @brief Preserve the entire requested window and the caller's error contracts.
/// @param plan Fixed path generation contract.
/// @param draw Joint sample used for both propagations.
/// @return A complete two-track ledger or a source error.
std::expected<tr::Ledger, mc::Error> generate(const Plan& plan, const mc::Draw& draw) {
    const auto& [a, b] = plan.objects;
    const auto primary = propagate(plan, a, draw);
    const auto secondary = propagate(plan, b, draw);
    const tr::NativeSource sources[] = {
        {primary, a.id, a.revision, {}, a.bounds, a.bounds_provenance},
        {secondary, b.id, b.revision, {}, b.bounds, b.bounds_provenance}};
    const auto& epochs = plan.epochs;
    auto ledger = tr::normalize(
        sources, {epochs.front(), epochs.back(), a.frame, plan.max_spacing, epochs.size() - 1});
    if (!ledger || !std::ranges::equal(ledger->edges(), epochs))
        return std::unexpected(mc::Error::source_failure);
    for (const auto& track : ledger->tracks())
        for (const auto& arc : track.arcs)
            if (arc.status != tr::Status::available || !arc.error || !arc.error->derivative_m)
                return std::unexpected(mc::Error::source_failure);
    return std::move(*ledger);
}
} // namespace

trajectory_mc::Source make_source(Plan plan) {
    return [ready = valid(plan), plan = std::move(plan)](const trajectory_mc::Draw& draw)
               -> std::expected<trajectory::Ledger, trajectory_mc::Error> {
        try {
            if (ready) return generate(plan, draw);
        } catch (...) {
            // A sampler, time provider or force evaluation can reject a realization.
        }
        return std::unexpected(trajectory_mc::Error::source_failure);
    };
}
} // namespace conjkit::astro
