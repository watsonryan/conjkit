/**
 * @file pair_screen.cpp
 * @brief Screen two normalized trajectories and resolve geometry and local probability per visit.
 * @author Watson
 */
#include <conjkit/pair_screen.hpp>
#include <conjkit/orbital_fleet.hpp>
#include <conjkit/encounter.hpp>
#include <conjkit/methods.hpp>
#include "../core/encounter_arithmetic.hpp"
#include "../screening/fleet/visit_support.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <span>

namespace conjkit::pair_screen {
namespace {
using namespace encounter::detail;

/// @brief Count TAI nanoseconds without signed overflow across the origin.
/// @param first Earlier instant.
/// @param last Later instant.
/// @return Nonnegative duration in integer nanoseconds.
std::uint64_t elapsed(Instant first, Instant last) {
    return std::uint64_t(last.tai_ns) - std::uint64_t(first.tai_ns);
}

/// @brief Subtract integer epochs before converting a local offset to binary64.
/// @param origin Local time origin.
/// @param t Epoch on the grid.
/// @return Signed difference in nanoseconds.
double delta_ns(Instant origin, Instant t) {
    return t >= origin ? static_cast<double>(elapsed(origin, t))
                       : -static_cast<double>(elapsed(t, origin));
}

/// @brief Convert a dyadic fraction of an analyzed slab to an outward integer bound.
/// @param grid Common sample grid.
/// @param point Slab index and fraction from the screening partition.
/// @param upper Round upward for an upper bound and downward for a lower bound.
/// @return Enclosing TAI instant.
Instant endpoint(std::span<const Instant> grid, schedule::detail::Point point, bool upper) {
    const auto [i, fraction] = point;
    // Normalization admits at most 2^53 ns per source interval. The residual resolves
    // products that round to an integer on the wrong side of the exact dyadic time.
    const double width = static_cast<double>(elapsed(grid[i], grid[i + 1]));
    const double product = width * fraction;
    auto ns = static_cast<std::int64_t>(upper ? std::ceil(product) : std::floor(product));
    if (product == static_cast<double>(ns)) {
        const double residual = std::fma(width, fraction, -product);
        if (upper && residual > 0.) ++ns;
        if (!upper && residual < 0.) --ns;
    }
    return {grid[i].tai_ns + ns};
}

/// @brief Retain interpolation residuals until the subtraction of geocentric states.
struct State {
    Row<3> position{}; ///< Position in the common inertial frame, in meters.
    Row<3> velocity{}; ///< Derivative of the selected interpolant, in meters per second.
};

/// @brief Evaluate the original source stencil to avoid differentiating rounded short subarcs.
/// @param arc Normalized arc supporting the query.
/// @param origin Integer midpoint of the enclosing TCA bracket.
/// @param offset_ns Signed fractional nanoseconds from that midpoint.
/// @return Inertial state on the source chord or Hermite cubic.
State sample(const trajectory::Arc& arc, Instant origin, double offset_ns) {
    const auto& stencil = arc.state;
    const Wide ns = static_cast<double>(elapsed(stencil.begin, stencil.end));
    const auto time = Wide{delta_ns(stencil.begin, origin)} + offset_ns;
    const auto u = time / ns;
    const auto seconds = time / 1.e9;
    const auto dt = ns / 1.e9;
    const auto& [p, q] = stencil.samples;
    State value;
    for (unsigned k = 0; k < 3; ++k) {
        const Wide x = p.position_m[k], dx = Wide{q.position_m[k]} - x;
        if (arc.profile == trajectory::Profile::linear) {
            value.position[k] = x + u * dx;
            value.velocity[k] = dx / dt;
            continue;
        }
        if (offset_ns == delta_ns(origin, stencil.end)) {
            value.position[k] = q.position_m[k];
            value.velocity[k] = q.velocity_mps[k];
            continue;
        }
        const Wide a = p.velocity_mps[k], b = q.velocity_mps[k];
        const auto c = 3. * dx - dt * (2. * a + b), d = dt * (a + b) - 2. * dx;
        value.position[k] = x + seconds * a + u * u * (c + u * d);
        value.velocity[k] = a + u * (2. * c + 3. * u * d) / dt;
    }
    return value;
}

/// @brief Nominal geometry at one epoch inside the certified minimum bracket.
struct Point {
    std::size_t slab;          ///< Source interval, right-hand at interior knots.
    double offset_ns;          ///< Fractional nanoseconds from the integer bracket midpoint.
    State primary;             ///< Reference for the primary RTN axes.
    CartesianState relative{}; ///< Secondary minus primary inertial state.
    double slope{};            ///< Half the derivative of squared distance, in m²/s.
};

/// @brief Refine a unique nominal minimum without shrinking its certified time enclosure.
/// @param ledger Complete source stencils on a common grid.
/// @param bracket Proven minimum bracket for this visit.
/// @param origin Integer midpoint of the bracket.
/// @param first First slab contributing to the visit.
/// @param last Last slab contributing to the visit.
/// @return Estimate from the nominal range derivative, or absent on an arithmetic failure.
std::optional<Point> estimate(const trajectory::Ledger& ledger, TcaWindow bracket, Instant origin,
                              std::size_t first, std::size_t last) {
    if (elapsed(bracket.earliest(), bracket.latest()) > (std::uint64_t{1} << 53)) return {};
    const auto grid = ledger.edges();
    for (auto i = first; i <= last; ++i) {
        const auto lo = std::max(grid[i], bracket.earliest());
        const auto hi = std::min(grid[i + 1], bracket.latest());
        if (lo > hi || (lo == grid[i + 1] && i < last)) continue;
        const auto at = [&](double offset) {
            Point p{i, offset, sample(ledger.tracks()[0].arcs[i], origin, offset)};
            const auto b = sample(ledger.tracks()[1].arcs[i], origin, offset);
            Wide slope;
            for (unsigned k = 0; k < 3; ++k) {
                const auto r = b.position[k] - p.primary.position[k];
                const auto v = b.velocity[k] - p.primary.velocity[k];
                p.relative.position_m[k] = r.hi;
                p.relative.velocity_mps[k] = v.hi;
                slope = slope + r * v;
            }
            p.slope = slope.hi;
            return p;
        };
        // Test the actual source knots, including a cusp between linear chords.
        // A singleton certificate can also be a one-sided domain minimum.
        auto a = at(delta_ns(origin, lo));
        if (!std::isfinite(a.slope)) return {};
        if (bracket.earliest() == bracket.latest() || a.slope == 0.) return a;
        if (a.slope > 0.) {
            if (lo > bracket.earliest()) return a;
            return {};
        }
        auto b = at(delta_ns(origin, hi));
        if (!std::isfinite(b.slope)) return {};
        if (b.slope <= 0. && hi == grid[i + 1] && i < last) continue;
        if (b.slope == 0.) return b;
        if (b.slope < 0.) return {};
        // Only the sign change within this one continuous stencil is refined.
        for (unsigned j = 0; j < 64; ++j) {
            const double u = std::midpoint(a.offset_ns, b.offset_ns);
            if (u == a.offset_ns || u == b.offset_ns) break;
            const auto p = at(u);
            if (!std::isfinite(p.slope)) return {};
            if (p.slope == 0.) return p;
            if (p.slope < 0.)
                a = p;
            else
                b = p;
        }
        return -a.slope < b.slope ? a : b;
    }
    return {};
}

/// @brief Resolve secondary minus primary along primary radial, transverse and normal axes.
/// @param primary Reference state on the nominal path.
/// @param delta Relative position in meters.
/// @return RTN displacement, absent for undefined or poorly conditioned axes.
std::optional<Vec3> rtn(const State& primary, Vec3 delta) {
    const auto length = [](const Row<3>& x) { return std::hypot(x[0].hi, x[1].hi, x[2].hi); };
    const auto r = length(primary.position), v = length(primary.velocity);
    if (!std::isnormal(r) || !std::isnormal(v)) return {};
    const auto radial = normalized(primary.position, r);
    const auto h = perpendicular(radial, normalized(primary.velocity, v));
    if (!(inner(h, h).hi > std::numeric_limits<double>::epsilon())) return {};
    const auto normal = normalized(h);
    const Row<3> d{delta[0], delta[1], delta[2]};
    return Vec3{inner(d, radial).hi, inner(d, perpendicular(normal, radial)).hi,
                inner(d, normal).hi};
}

/// @brief Convert a trajectory support status to a stable diagnostic.
/// @param status Original state or covariance bracket status.
/// @return Static identifier, or an empty string for usable support.
std::string_view reason(trajectory::Status status) {
    static constexpr std::string_view names[]{"",
                                              "outside_product",
                                              "gap",
                                              "outside_usable_window",
                                              "outside_validity",
                                              "unsupported_frame",
                                              "unsupported_interpolation",
                                              "spacing_limit",
                                              "missing_covariance",
                                              "invalid_covariance",
                                              "arithmetic_range"};
    static_assert(std::size(names) == unsigned(trajectory::Status::arithmetic_range) + 1);
    return names[unsigned(status)];
}

/// @brief Preserve why the diagnostic cannot isolate a single minimum.
/// @param issue Original minimum diagnosis.
/// @return Static identifier for the unresolved visit.
std::string_view reason(orbital_fleet::MinimumIssue issue) {
    static constexpr std::string_view names[]{"stale",
                                              "missing_coverage",
                                              "work_limit",
                                              "no_visit",
                                              "unconfirmed",
                                              "multiple_visits",
                                              "plateau",
                                              "competing_extrema",
                                              "unsupported_boundary",
                                              "unproved_curvature",
                                              "time_range"};
    static_assert(std::size(names) == unsigned(orbital_fleet::MinimumIssue::time_range) + 1);
    return names[unsigned(issue)];
}

/// @brief Interpolate the inertial marginal only between valid joint covariance samples.
/// @param track Source track, including independent covariance support.
/// @param i Slab containing the corrected epoch.
/// @param offset_ns Signed offset in nanoseconds from the TCA bracket midpoint.
/// @param[in,out] body Object with inertial basis and axes already set.
/// @return A diagnostic on failure or an empty string on success.
std::string_view covariance(const trajectory::Track& track, std::size_t i, double offset_ns,
                            encounter::Object& body) {
    const auto& arc = track.arcs[i];
    if (arc.profile != trajectory::Profile::cubic) return "linear_interpolation";
    if (arc.covariance_status != trajectory::Status::available)
        return reason(arc.covariance_status);
    const auto& cov = arc.covariance;
    if (offset_ns < delta_ns(body.epoch, cov.begin) || offset_ns > delta_ns(body.epoch, cov.end))
        return "outside_window";
    for (const auto& sample : cov.samples) {
        // An identity transition tests the full 6x6 matrix for positive semidefiniteness,
        // including position-only data with a zero velocity block.
        const trajectory::Boundary identity{body.epoch, trajectory::BoundaryKind::smooth,
                                            arc.frame};
        if (!trajectory::assess_transition(track.id, identity, sample, sample).compatible())
            return "invalid_covariance";
        for (unsigned j = 0; j < 3; ++j)
            std::copy_n(sample[j].begin(), 3, body.covariance_m2[j].begin());
        if (!encounter::inertial_covariance(body)) return "invalid_covariance";
    }
    const auto time = Wide{delta_ns(cov.begin, body.epoch)} + offset_ns;
    const double u = (time / static_cast<double>(elapsed(cov.begin, cov.end))).hi;
    if (!(u >= 0. && u <= 1.)) return "outside_window";
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            body.covariance_m2[i][j] = std::lerp(cov.samples[0][i][j], cov.samples[1][i][j], u);
    return {};
}

/// @brief Match each pair-screen selector to the corresponding circular estimator.
constexpr std::array keys{methods::Method::disk, methods::Method::elrod,
                          methods::Method::foster_circle, methods::Method::principal_circle};
static_assert(keys.size() == unsigned(Method::principal_circle) + 1);

/// @brief Preserve each estimator's outcome independently of the other results.
/// @param row One record from the ordered comparison.
/// @param[out] pc_value Destination for a successful probability.
/// @return An empty string or the reason the calculation did not produce an estimate.
std::string_view extract(const methods::Record& row,
                         std::optional<CollisionProbability>& pc_value) {
    if (!row.outcome) {
        const auto& error = row.outcome.error();
        if (const auto* e = std::get_if<pc::Error>(&error))
            return pc::error_name(*e).substr(std::string_view{"pc."}.size());
        if (const auto* e = std::get_if<pc::FosterError>(&error)) {
            static constexpr std::string_view names[]{"invalid_input", "undefined_axis",
                                                      "covariance", "numerical_range",
                                                      "no_convergence"};
            static_assert(std::size(names) == unsigned(pc::FosterError::no_convergence) + 1);
            return names[unsigned(*e)];
        }
        return "invalid_method";
    }
    std::visit(
        [&](const auto& value) {
            if constexpr (requires { value.probability; })
                pc_value = CollisionProbability{value.probability};
            else if constexpr (requires { value.estimate.probability; })
                pc_value = CollisionProbability{value.estimate.probability};
        },
        *row.outcome);
    return pc_value ? "" : "invalid_method";
}

/// @brief Project once and evaluate the selected estimators on that encounter plane.
/// @param ledger Frozen pair on the common time grid.
/// @param request Selected estimators, minimum speed and independence assumption.
/// @param radius Combined hard-body radius if both physical radii are known.
/// @param time Integer midpoint of the nominal time bracket.
/// @param point Nominal TCA estimate and corresponding relative state.
/// @param[in,out] visit Visit with a certified TCA bracket.
/// @return The single-method diagnostic or a failure shared by the whole comparison.
std::string_view probability(const trajectory::Ledger& ledger, const Request& request,
                             std::optional<HardBodyRadius> radius, Instant time, const Point& point,
                             Visit& visit) {
    if (!radius) return "missing_radius";
    if (!visit.miss_m || !visit.speed_mps) return "numerical_range";
    if (!request.independent) return "missing_dependence";
    const auto grid = ledger.edges();
    const auto& bracket = *visit.tca;
    if (bracket.earliest() <= grid.front() || bracket.latest() >= grid.back())
        return "window_boundary";
    std::array<encounter::Object, 2> objects{};
    // With inertial covariances the projection is invariant to a common translation
    // and boost. Use the compensated relative state to retain small separations.
    objects[1].state = point.relative;
    for (unsigned n = 0; n < 2; ++n) {
        const auto& track = ledger.tracks()[n];
        const auto& arc = track.arcs[point.slab];
        if (arc.profile != trajectory::Profile::cubic) return "linear_interpolation";
        for (const auto& edge : track.transitions)
            if (edge.epoch >= bracket.earliest() && edge.epoch <= bracket.latest() &&
                (edge.kind != trajectory::BoundaryKind::smooth || !edge.compatible()))
                return "trajectory_transition";
        auto& body = objects[n];
        body.epoch = time;
        body.frame =
            arc.frame == ReferenceFrame::gcrf ? encounter::Frame::gcrf : encounter::Frame::eme2000;
        body.basis = encounter::Basis::inertial;
        // Each object owns its covariance grid. At a continuous shared knot one
        // object's last supported interval may meet the other's first.
        auto i = point.slab;
        if (i && point.offset_ns == delta_ns(time, grid[i]) && !arc.impulse_at_start &&
            arc.covariance_status != trajectory::Status::available &&
            track.arcs[i - 1].status == trajectory::Status::available &&
            track.arcs[i - 1].covariance_status == trajectory::Status::available)
            --i;
        if (const auto why = covariance(track, i, point.offset_ns, body); !why.empty()) return why;
    }
    const double left = (point.offset_ns - delta_ns(time, bracket.earliest())) * 1.e-9;
    const double right = (delta_ns(time, bracket.latest()) - point.offset_ns) * 1.e-9;
    const auto p = encounter::prepare(objects[0], objects[1], encounter::Independent{},
                                      {request.minimum_speed_mps, std::max(left, right)});
    if (!p) return encounter::error_name(p.error()).substr(std::string_view{"encounter."}.size());
    if (p->offset_s < -left || p->offset_s > right) return "outside_window";
    const std::span<const Method> selected =
        request.method ? std::span{&*request.method, 1} : std::span{request.methods};
    std::array<methods::Request, keys.size()> plan{};
    std::array<methods::Record, keys.size()> rows{};
    for (std::size_t i = 0; i < selected.size(); ++i)
        plan[i].method = keys[unsigned(selected[i])];
    if (!methods::evaluate(p->plane, radius->meters, std::span{plan}.first(selected.size()),
                           {selected.size(), 0}, rows))
        return "invalid_method";
    if (request.method) return extract(rows[0], visit.pc);
    for (std::size_t i = 0; i < selected.size(); ++i) {
        auto& estimate = visit.estimates[i];
        estimate.reason = extract(rows[i], estimate.pc);
    }
    return {};
}

/// @brief Preserve candidate support and separate clipped endpoints from proved crossings.
/// @param ledger Frozen pair.
/// @param pair Ordered contact cells on the ledger.
/// @param j Visit index.
/// @param request Statistical settings.
/// @param radius Combined radius if both physical radii were supplied.
/// @return Candidate with each independently supported geometric and statistical quantity.
Visit characterize(const trajectory::Ledger& ledger, const orbital_fleet::Pair& pair, std::size_t j,
                   const Request& request, std::optional<HardBodyRadius> radius) {
    const auto grid = ledger.edges();
    const auto& study = pair.detail;
    const auto& v = study.visits[j];
    const auto& a = study.cells[v.first_cell];
    const auto& b = study.cells[v.end_cell - 1];
    Visit visit;
    visit.confirmed = v.confirmed;
    visit.begin = endpoint(grid, {a.slab, a.begin_fraction}, false);
    visit.end = endpoint(grid, {b.slab, b.end_fraction}, true);
    if (const auto core = schedule::detail::interior(study, v.first_cell, v.end_cell, true)) {
        // A connected interior has an entry only if the leading edge is bracketed
        // by a known outside point. The same rule excludes a clipped exit.
        const auto outside = screen::Occupancy::outside;
        if (a.begin_fraction > 0. || study.boundaries[a.slab].after == outside)
            visit.entry = *TcaWindow::between(visit.begin, endpoint(grid, core->begin, true));
        if (b.end_fraction < 1. || study.boundaries[b.slab + 1].before == outside)
            visit.exit = *TcaWindow::between(endpoint(grid, core->end, false), visit.end);
    }
    visit.pc_reason = request.method ? "unresolved_tca" : "not_requested";
    visit.estimates.reserve(request.methods.size());
    for (const auto method : request.methods)
        visit.estimates.push_back({method, {}, "unresolved_tca"});
    const auto minimum = orbital_fleet::diagnose_minimum(pair, ledger, j);
    if (!minimum) {
        visit.tca_reason = reason(minimum.error());
        return visit;
    }
    visit.tca = *minimum;
    const Instant t{std::midpoint(minimum->earliest().tai_ns, minimum->latest().tai_ns)};
    const auto point = estimate(ledger, *minimum, t, a.slab, b.slab);
    if (!point) {
        visit.tca_reason = "numerical_range";
        return visit;
    }
    visit.tca_offset_ns = point->offset_ns;
    const auto& relative = point->relative;
    const auto norm = [](Vec3 x) { return std::hypot(x[0], x[1], x[2]); };
    const auto miss = norm(relative.position_m);
    const auto speed = norm(relative.velocity_mps);
    if (std::isfinite(miss)) {
        visit.miss_m = miss;
        if (radius) visit.clearance_m = miss - radius->meters;
        visit.rtn_m = rtn(point->primary, relative.position_m);
    }
    if (std::isfinite(speed)) {
        visit.velocity_mps = relative.velocity_mps;
        visit.speed_mps = speed;
    }
    if (request.method || !visit.estimates.empty()) {
        const auto why = probability(ledger, request, radius, t, *point, visit);
        if (request.method)
            visit.pc_reason = why;
        else if (!why.empty())
            for (auto& row : visit.estimates)
                row.reason = why;
    }
    return visit;
}

/// @brief Decide the existential contact question independently of other unclassified intervals.
/// @param study Scan of exactly one pair.
/// @return A hit, complete exclusion, or unresolved contact.
Decision decision(const orbital_fleet::Study& study) {
    if (study.coverage.hits) return Decision::inside;
    return study.classified() && study.coverage.outside == study.coverage.total
               ? Decision::outside
               : Decision::indeterminate;
}

/// @brief Identify the first barrier to classifying this interval.
/// @param row Primary and secondary support and the resulting screening disposition.
/// @return A static gap reason or an empty string for a classified interval.
std::string_view gap(const orbital_fleet::Record& row) {
    using enum fleet::Status;
    switch (row.status) {
    case fault:
        return "screening_fault";
    case unresolved:
        return "unresolved_contact";
    case fleet::Status::gap:
        if (row.primary_status != trajectory::Status::available) return reason(row.primary_status);
        if (row.secondary_status != trajectory::Status::available)
            return reason(row.secondary_status);
        return "missing_motion_bounds";
    case hit:
    case outside:
        return {};
    }
    return "screening_fault";
}
} // namespace

std::expected<Result, Error> evaluate(const trajectory::Ledger& ledger, const Request& request) {
    const auto grid = ledger.edges();
    const auto positive = [](double x) { return std::isfinite(x) && x > 0.; };
    if (ledger.tracks().size() != 2 || grid.size() < 2 ||
        !positive(request.refinement.tolerance_s) || !request.refinement.max_nodes ||
        request.refinement.max_depth > screen::max_refinement_depth ||
        !positive(request.minimum_speed_mps) ||
        (request.method && (unsigned(*request.method) >= keys.size() || !request.methods.empty())))
        return std::unexpected(Error::invalid_input);
    std::array<bool, keys.size()> seen{};
    for (const auto method : request.methods) {
        const auto index = unsigned(method);
        if (index >= seen.size() || seen[index]) return std::unexpected(Error::invalid_input);
        seen[index] = true;
    }
    if (!positive(request.sphere.radius_m)) return std::unexpected(Error::invalid_radius);
    for (const auto r : {request.primary, request.secondary})
        if (r && (!positive(r->meters) || r->meters > request.sphere.radius_m))
            return std::unexpected(Error::invalid_radius);
    Result result;
    if (request.primary && request.secondary) {
        const double sum = request.primary->meters + request.secondary->meters;
        if (sum > request.sphere.radius_m) return std::unexpected(Error::invalid_radius);
        result.combined = HardBodyRadius{sum};
    }
    const auto scan = [&](screen::Sphere ball) {
        const std::vector<std::optional<schedule::Sweep>> shapes(grid.size() - 1,
                                                                 schedule::Sweep{ball, ball});
        return orbital_fleet::scan({ledger, shapes, digest::sha256("conjkit.pair.sphere.v1"),
                                    request.refinement, ledger.tracks().front().id});
    };
    const auto screen = scan(request.sphere);
    if (!screen || screen->pairs.size() != 1) return std::unexpected(Error::screening_failure);
    result.decision = decision(*screen);
    result.complete = screen->classified();
    result.coverage = screen->coverage;
    const auto& pair = screen->pairs.front();
    for (std::size_t i = 0; i < pair.records.size(); ++i) {
        if (const auto why = gap(pair.records[i]); !why.empty())
            result.gaps.push_back({grid[i], grid[i + 1], why});
    }
    for (std::size_t j = 0; j < pair.detail.visits.size(); ++j)
        result.visits.push_back(characterize(ledger, pair, j, request, result.combined));

    // A screening hit alone cannot prove physical contact. Recheck the entire path
    // at the summed radius, independently of whether a unique minimum was isolated.
    if (result.combined) {
        if (result.decision == Decision::outside ||
            result.combined->meters == request.sphere.radius_m)
            result.contact = result.decision;
        else {
            const auto physical = scan(screen::Sphere{result.combined->meters});
            if (!physical) return std::unexpected(Error::screening_failure);
            result.contact = decision(*physical);
        }
    }
    return result;
}
} // namespace conjkit::pair_screen
