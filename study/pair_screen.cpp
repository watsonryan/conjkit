/**
 * @file pair_screen.cpp
 * @brief Screen two normalized trajectories and resolve geometry and local probability per visit.
 * @author Watson
 */
#include <conjkit/pair_analysis.hpp>
#include <conjkit/orbital_fleet.hpp>
#include "pair_probability.hpp"
#include "screening/fleet/visit_support.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <span>
#include <utility>

namespace conjkit::pair_screen {
namespace {
using namespace detail;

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

/// @brief Prepare an encounter plane under a specified source covariance requirement.
/// @param ledger Frozen pair on the common time grid.
/// @param request Local probability controls.
/// @param bracket Certified closest approach interval.
/// @param time Integer midpoint of the bracket.
/// @param point Estimated relative state at closest approach.
/// @param semidefinite Permit exact zero pivots for methods that condition the projected plane.
/// @return Unadjusted plane or a projection failure.
std::expected<pc::Plane, Reason> project(const trajectory::Ledger& ledger, const Request& request,
                                         const TcaWindow& bracket, Instant time, const Point& point,
                                         bool semidefinite) {
    const auto grid = ledger.edges();
    if (bracket.earliest() <= grid.front() || bracket.latest() >= grid.back())
        return std::unexpected(Reason::window_boundary);
    std::array<encounter::Object, 2> objects{};
    // With inertial covariances the projection is invariant to a common translation
    // and boost. Use the compensated relative state to retain small separations.
    objects[1].state = point.relative;
    for (unsigned n = 0; n < 2; ++n) {
        const auto& track = ledger.tracks()[n];
        const auto& arc = track.arcs[point.slab];
        if (arc.profile != trajectory::Profile::cubic)
            return std::unexpected(Reason::linear_interpolation);
        for (const auto& edge : track.transitions)
            if (edge.epoch >= bracket.earliest() && edge.epoch <= bracket.latest() &&
                (edge.kind != trajectory::BoundaryKind::smooth || !edge.compatible()))
                return std::unexpected(Reason::trajectory_transition);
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
        if (track.arcs[i].profile != trajectory::Profile::cubic)
            return std::unexpected(Reason::linear_interpolation);
        if (const auto why =
                covariance(track.id, track.arcs[i], point.offset_ns, body, nullptr, semidefinite);
            why != Reason::none)
            return std::unexpected(why);
    }
    const double left = (point.offset_ns - delta_ns(time, bracket.earliest())) * 1.e-9;
    const double right = (delta_ns(time, bracket.latest()) - point.offset_ns) * 1.e-9;
    const auto p =
        encounter::prepare(objects[0], objects[1], encounter::Independent{},
                           {request.minimum_speed_mps, std::max(left, right), semidefinite});
    if (!p) return std::unexpected(reason(p.error()));
    if (p->offset_s < -left || p->offset_s > right) return std::unexpected(Reason::outside_window);
    return p->plane;
}

/// @brief Reuse a strict projection wherever possible. Only named CARA methods can retry
/// with semidefinite inputs. Each result retains the same eligibility it has in isolation.
/// @param ledger Frozen pair on the common time grid.
/// @param request Selected estimators, covariance policy and independence assertion.
/// @param radius Combined hard-body radius when both radii are known.
/// @param time Integer midpoint of the nominal time bracket.
/// @param point Nominal TCA estimate and corresponding relative state.
/// @param[in,out] visit Visit with a certified TCA bracket.
void probability(const trajectory::Ledger& ledger, const Request& request,
                 std::optional<HardBodyRadius> radius, Instant time, const Point& point,
                 Visit& visit) {
    const auto prepare = [&](bool semidefinite) -> std::expected<pc::Plane, Reason> {
        if (!radius) return std::unexpected(Reason::missing_radius);
        if (!visit.miss_m || !visit.speed_mps) return std::unexpected(Reason::numerical_range);
        if (!request.independent) return std::unexpected(Reason::missing_dependence);
        return project(ledger, request, *visit.tca, time, point, semidefinite);
    };
    const auto strict = prepare(false);
    const auto named = !strict && accepts_semidefinite(request) ? prepare(true) : strict;
    const auto& external = request.prepare_plane ? strict : named;
    if (external) visit.plane = *external;
    visit.plane_reason = external ? Reason::none : external.error();
    const auto estimate = [&](Method method, auto& value, auto& audit, Estimate* details) {
        const auto& plane = method == Method::disk ? strict : named;
        if (!plane) return plane.error();
        return integrate(*plane, *radius, method, request.covariance_policy, value, audit, details);
    };
    if (request.method)
        visit.pc_reason = estimate(*request.method, visit.pc, visit.covariance, nullptr);
    for (auto& row : visit.estimates)
        row.reason = estimate(row.method, row.pc, row.covariance, &row);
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
    visit.pc_reason = request.method ? Reason::unresolved_tca : Reason::not_requested;
    const bool needs_plane = request.prepare_plane || request.method || !request.methods.empty();
    if (needs_plane) visit.plane_reason = Reason::unresolved_tca;
    visit.estimates.reserve(request.methods.size());
    for (const auto method : request.methods)
        visit.estimates.push_back({method, {}, Reason::unresolved_tca});
    const auto minimum = orbital_fleet::diagnose_minimum(pair, ledger, j);
    if (!minimum) {
        visit.tca_reason = reason(minimum.error());
        return visit;
    }
    visit.tca = *minimum;
    const Instant t{std::midpoint(minimum->earliest().tai_ns, minimum->latest().tai_ns)};
    const auto point = estimate(ledger, *minimum, t, a.slab, b.slab);
    if (!point) {
        visit.tca_reason = Reason::numerical_range;
        return visit;
    }
    visit.tca_offset_ns = point->offset_ns;
    const auto& relative = point->relative;
    const auto miss = numerics::norm(relative.position_m);
    const auto speed = numerics::norm(relative.velocity_mps);
    if (std::isfinite(miss)) {
        visit.miss_m = miss;
        if (radius) visit.clearance_m = miss - radius->meters;
        visit.rtn_m = rtn(point->primary, relative.position_m);
    }
    if (std::isfinite(speed)) {
        visit.velocity_mps = relative.velocity_mps;
        visit.speed_mps = speed;
    }
    if (needs_plane) probability(ledger, request, radius, t, *point, visit);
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
/// @return The reason for a gap, or Reason::none for a classified interval.
Reason gap(const orbital_fleet::Record& row) {
    using enum fleet::Status;
    switch (row.status) {
    case fault:
        return Reason::screening_fault;
    case unresolved:
        return Reason::unresolved_contact;
    case fleet::Status::gap:
        if (row.primary_status != trajectory::Status::available) return reason(row.primary_status);
        if (row.secondary_status != trajectory::Status::available)
            return reason(row.secondary_status);
        return Reason::missing_motion_bounds;
    case hit:
    case outside:
        return Reason::none;
    }
    return Reason::screening_fault;
}

/// @brief Validate the shared numerical settings before reading a trajectory.
/// @param request Geometry, method choices and numerical limits.
/// @return Success or a radius or settings error.
std::expected<void, Error> validate(const Request& request) noexcept {
    const auto positive = [](double x) { return std::isfinite(x) && x > 0.; };
    if (!positive(request.refinement.tolerance_s) || !request.refinement.max_nodes ||
        request.refinement.max_depth > screen::max_refinement_depth ||
        !positive(request.minimum_speed_mps) || !pc::valid_policy(request.covariance_policy) ||
        (request.method &&
         (unsigned(*request.method) >= all_methods.size() || !request.methods.empty())))
        return std::unexpected(Error::invalid_input);
    std::array<bool, all_methods.size()> seen{};
    for (const auto method : request.methods) {
        const auto index = unsigned(method);
        if (index >= seen.size() || seen[index]) return std::unexpected(Error::invalid_input);
        seen[index] = true;
    }
    if (!valid_radii(request)) return std::unexpected(Error::invalid_radius);
    return {};
}

/// @brief Construct common settings for the two independent-error probability requests.
/// @param sphere Screening threshold.
/// @param radii Physical radii in ledger order.
/// @param options Encounter and screening settings.
/// @return Settings awaiting the method selection and validation.
Request independent_request(screen::Sphere sphere, BodyRadii radii, AnalysisOptions options) {
    Request request{};
    request.sphere = sphere;
    request.primary = radii.primary;
    request.secondary = radii.secondary;
    request.independent = true;
    request.minimum_speed_mps = options.minimum_speed_mps;
    request.covariance_policy = options.covariance_policy;
    request.refinement = options.refinement;
    return request;
}
} // namespace

Analysis::Analysis(Request request) : request_(std::move(request)) {
}

std::expected<Analysis, Error> Analysis::geometry(screen::Sphere sphere,
                                                  std::optional<BodyRadii> radii,
                                                  screen::RefinementOptions refinement) {
    Request request{};
    request.sphere = sphere;
    request.refinement = refinement;
    if (radii) {
        request.primary = radii->primary;
        request.secondary = radii->secondary;
    }
    if (const auto valid = validate(request); !valid) return std::unexpected(valid.error());
    return Analysis{std::move(request)};
}

std::expected<Analysis, Error> Analysis::single(screen::Sphere sphere, BodyRadii radii,
                                                encounter::Independent, Method method,
                                                AnalysisOptions options) {
    auto request = independent_request(sphere, radii, options);
    request.method = method;
    if (const auto valid = validate(request); !valid) return std::unexpected(valid.error());
    return Analysis{std::move(request)};
}

std::expected<Analysis, Error> Analysis::comparison(screen::Sphere sphere, BodyRadii radii,
                                                    encounter::Independent,
                                                    std::span<const Method> methods,
                                                    AnalysisOptions options) {
    if (methods.empty() || methods.size() > all_methods.size())
        return std::unexpected(Error::invalid_input);
    auto request = independent_request(sphere, radii, options);
    request.methods.assign(methods.begin(), methods.end());
    if (const auto valid = validate(request); !valid) return std::unexpected(valid.error());
    return Analysis{std::move(request)};
}

std::expected<Result, Failure> Analysis::evaluate(const trajectory::Ledger& ledger) const {
    return pair_screen::evaluate(ledger, request_);
}

std::expected<Result, Failure> evaluate(const trajectory::Ledger& ledger, const Request& request) {
    const auto grid = ledger.edges();
    if (ledger.tracks().size() != 2 || grid.size() < 2)
        return std::unexpected(Error::invalid_input);
    if (const auto valid = validate(request); !valid) return std::unexpected(valid.error());
    Result result;
    if (request.primary && request.secondary)
        result.combined = HardBodyRadius{request.primary->meters + request.secondary->meters};
    const auto scan = [&](screen::Sphere ball) {
        const std::vector<std::optional<schedule::Sweep>> shapes(grid.size() - 1,
                                                                 schedule::Sweep{ball, ball});
        return orbital_fleet::scan({ledger, shapes, digest::sha256("conjkit.pair.sphere.v1"),
                                    request.refinement, ledger.tracks().front().id});
    };
    // A screen that cannot run is not a fault of the pair. Its failure passes through.
    const auto forward = [](const orbital_fleet::Failure& failure) {
        return std::unexpected(std::visit([](auto e) -> Failure { return e; }, failure));
    };
    const auto screen = scan(request.sphere);
    if (!screen) return forward(screen.error());
    if (screen->pairs.size() != 1) return std::unexpected(Error::screening_failure);
    result.decision = decision(*screen);
    result.complete = screen->classified();
    result.coverage = screen->coverage;
    const auto& pair = screen->pairs.front();
    for (std::size_t i = 0; i < pair.records.size(); ++i) {
        if (const auto why = gap(pair.records[i]); why != Reason::none)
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
            if (!physical) return forward(physical.error());
            result.contact = decision(*physical);
        }
    }
    return result;
}

/// @brief Map a pair-screen estimator to its entry in the method registry.
/// @param method Estimator selected for a screen.
/// @return Registry identity, or methods::Method::unknown for an invalid value.
methods::Method registered(Method method) noexcept {
    constexpr std::array keys{methods::Method::disk, methods::Method::elrod,
                              methods::Method::foster_circle, methods::Method::principal_circle};
    const auto index = static_cast<std::size_t>(method);
    return index < keys.size() ? keys[index] : methods::Method::unknown;
}

std::string_view method_id(Method method) noexcept {
    const auto* entry = methods::describe(registered(method));
    return entry ? entry->name : std::string_view{};
}

std::optional<Method> find_method(std::string_view text) noexcept {
    for (const auto method : all_methods)
        if (text == method_name(method) || text == method_id(method)) return method;
    return {};
}
} // namespace conjkit::pair_screen
