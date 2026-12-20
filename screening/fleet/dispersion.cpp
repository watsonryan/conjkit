/**
 * @file dispersion.cpp
 * @brief Split nominal fleet slabs and apply discrete inertial free-drift impulses.
 * @author Watson
 */
#include <conjkit/dispersion.hpp>

#include "dispersion_bounds.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <map>
#include <set>
#include <utility>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "Impulse drift evaluation requires strict floating point"
#endif

namespace conjkit::dispersion {
namespace {
/// @brief Check one inertial position or velocity.
/// @param values Cartesian components in meters or meters per second.
/// @return True when all three components are finite.
bool finite(const Vec3& values) {
    return std::ranges::all_of(values, [](double x) { return std::isfinite(x); });
}

/// @brief Check every component of a trajectory state.
/// @param state Nominal or perturbed inertial state in SI units.
/// @return True when all six components are finite.
bool finite(const CartesianState& state) {
    return finite(state.position_m) && finite(state.velocity_mps);
}

/// @brief Evaluate the constant velocity model from a single original left endpoint.
/// @param state Inertial state in meters and meters per second.
/// @param dt Elapsed seconds within the same closed slab.
/// @return Rounded state with unchanged velocity. Nonfinite values remain diagnostic faults.
CartesianState drift(CartesianState state, double dt) {
    if (dt != 0.) {
        for (std::size_t k = 0; k < 3; ++k)
            state.position_m[k] = std::fma(state.velocity_mps[k], dt, state.position_m[k]);
    }
    return state;
}

/// @brief Validate a burn time and the applied velocity vector.
/// @param edges Original shared time grid in seconds.
/// @param candidate Concrete candidate or deviation with actual impulse values.
/// @return Structural error for the scenario, or no error.
std::optional<Error> validate(std::span<const double> edges, const Candidate& candidate) {
    const auto [a, b] = candidate.window_s;
    if (!(edges.front() <= a && a <= b && b <= edges.back())) return Error::invalid_window;
    const auto t = candidate.ignition_s;
    if (!(a <= t && t <= b && edges.front() < t && t < edges.back()))
        return Error::invalid_ignition;
    if (!finite(candidate.delta_v_mps)) return Error::invalid_impulse;
    return {};
}

/// @brief Validate the whole scenario graph and construct the union of all required edges.
/// @param[in,out] edges Original time edges in seconds, replaced with sorted unique split edges.
/// @param candidates Candidate impulses in caller order.
/// @param deviations Timing and velocity adjustments in caller order.
/// @return Paths with resolved impulse metadata or a structural error.
std::expected<std::vector<Path>, Error> prepare(std::vector<double>& edges,
                                                std::span<const Candidate> candidates,
                                                std::span<const Deviation> deviations) {
    std::vector<Path> paths;
    std::map<std::uint64_t, const Candidate*> parents;
    std::set<std::uint64_t> ids;
    for (const auto& candidate : candidates) {
        if (!candidate.id || !ids.insert(candidate.id).second)
            return std::unexpected(Error::invalid_id);
        if (auto error = validate(edges, candidate)) return std::unexpected(*error);
        parents.emplace(candidate.id, &candidate);
        paths.push_back({candidate.id,
                         {},
                         candidate.window_s,
                         candidate.ignition_s,
                         candidate.delta_v_mps,
                         {},
                         {},
                         {},
                         {},
                         {}});
    }
    for (const auto& deviation : deviations) {
        if (!deviation.id || !ids.insert(deviation.id).second)
            return std::unexpected(Error::invalid_id);
        const auto parent = parents.find(deviation.candidate_id);
        if (parent == parents.end()) return std::unexpected(Error::missing_candidate);
        Candidate actual = *parent->second;
        actual.ignition_s = deviation.ignition_s;
        for (std::size_t k = 0; k < 3; ++k)
            actual.delta_v_mps[k] += deviation.error_mps[k];
        if (auto error = validate(edges, actual)) return std::unexpected(*error);
        paths.push_back({deviation.id,
                         deviation.candidate_id,
                         actual.window_s,
                         actual.ignition_s,
                         actual.delta_v_mps,
                         {},
                         {},
                         {},
                         {},
                         {}});
        for (unsigned k = 0; k < 3; ++k)
            paths.back().delta_v_residual_mps[k] = detail::residual(
                parent->second->delta_v_mps[k], deviation.error_mps[k], actual.delta_v_mps[k]);
    }
    for (const auto& candidate : candidates) {
        edges.push_back(candidate.window_s.begin_s);
        edges.push_back(candidate.window_s.end_s);
    }
    for (const auto& path : paths)
        edges.push_back(path.ignition_s);
    std::ranges::sort(edges);
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    for (auto& path : paths)
        path.edge = static_cast<std::size_t>(std::ranges::lower_bound(edges, path.ignition_s) -
                                             edges.begin());
    return paths;
}

/// @brief Associate each split interval with its independent original arc.
/// @param original Strictly increasing nominal time grid in seconds.
/// @param split Ordered superset of original edges in seconds.
/// @return Original slab index for each new slab.
std::vector<std::size_t> mapping(std::span<const double> original, std::span<const double> split) {
    std::vector<std::size_t> indices(split.size() - 1);
    std::size_t source = 0;
    for (std::size_t i = 0; i < indices.size(); ++i) {
        if (original[source + 1] <= split[i]) ++source;
        indices[i] = source;
    }
    return indices;
}

/// @brief Apply the persistent free-drift response to one rounded primary state.
/// @param path Applied impulse and signed low part.
/// @param state State from the independent source slab at the new edge.
/// @param dt Seconds from ignition.
/// @param duration Closed slab duration in seconds.
/// @return Rounded diagnostic state or a range error.
std::expected<CartesianState, Break> advance(const Path& path, CartesianState state, double dt,
                                             double duration) {
    if (!std::isfinite(dt)) return std::unexpected(Break::arithmetic_range);
    for (unsigned k = 0; k < 3; ++k) {
        for (double increment : {path.delta_v_mps[k], path.delta_v_residual_mps[k]}) {
            if (increment == 0.) continue;
            state.position_m[k] = std::fma(increment, dt, state.position_m[k]);
            state.velocity_mps[k] += increment;
        }
    }
    if (!finite(state) || !finite(drift(state, duration)))
        return std::unexpected(Break::arithmetic_range);
    return state;
}

/// @brief Generate rounded primary diagnostics directly from the independent source states.
/// @param path Scenario receiving the closed one-sided burn states and any interruption.
/// @param primary Original protected object.
/// @param original Original edges in seconds.
/// @param edges Refined edges in seconds.
/// @param source Original slab for each split slab.
void generate(Path& path, const fleet::Track& primary, std::span<const double> original,
              std::span<const double> edges, std::span<const std::size_t> source) {
    path.states.resize(source.size());
    for (std::size_t i = 0; i < source.size(); ++i) {
        const auto j = source[i];
        const auto& slot = primary.states[j];
        const auto fault = !slot            ? std::optional{Break::missing_state}
                           : !finite(*slot) ? std::optional{Break::invalid_state}
                                            : std::nullopt;
        if (i < path.edge) {
            if (slot) path.states[i] = drift(*slot, edges[i] - original[j]);
            if (i + 1 != path.edge) continue;
            if (fault) {
                path.failure = Interruption{path.edge, *fault};
                break;
            }
            const auto left = drift(*slot, path.ignition_s - original[j]);
            if (!finite(left)) {
                path.failure = Interruption{path.edge, Break::arithmetic_range};
                break;
            }
            path.before = left;
            continue;
        }
        if (fault) {
            path.failure = Interruption{i, *fault};
            break;
        }
        auto next = advance(path, drift(*slot, edges[i] - original[j]), edges[i] - path.ignition_s,
                            edges[i + 1] - edges[i]);
        if (!next) {
            path.failure = Interruption{i, next.error()};
            break;
        }
        path.states[i] = *next;
    }
    path.after = path.states[path.edge];
}

/// @brief Screen one pair in source coordinates before the split can round absolute positions.
/// @param plan Validated nominal plan.
/// @param primary Protected track on the original grid.
/// @param other Secondary track on the original grid.
/// @param source Original slab index.
/// @param slab Split slab index.
/// @param interval Closed split time window in seconds.
/// @param burn Active impulse or null for unchanged motion.
/// @return Fully classified row, including unavailable states and faults.
fleet::Record evaluate(const fleet::Plan& plan, const fleet::Track& primary,
                       const fleet::Track& other, std::size_t source, std::size_t slab,
                       screen::Window interval, const Path* burn) {
    fleet::Record row{primary.id, other.id, slab, fleet::Status::gap, {}, {}};
    const auto& a = primary.states[source];
    const auto& b = other.states[source];
    if (!a || !b || (burn && !burn->states[slab])) return row;
    if (!finite(*a) || !finite(*b)) {
        row.status = fleet::Status::fault;
        row.fault = screen::Error::invalid_motion;
        return row;
    }
    const auto arc =
        detail::rebase(*a, *b, {plan.edges_s[source], plan.edges_s[source + 1]}, interval, burn);
    const auto pass =
        arc.and_then([&](const auto& motion) { return detail::classify(motion, plan.volume); });
    if (!pass) {
        row.status = fleet::Status::fault;
        row.fault = pass.error();
        return row;
    }
    row.pass = *pass;
    row.status = pass->contact == screen::Contact::outside      ? fleet::Status::outside
                 : pass->contact == screen::Contact::intersects ? fleet::Status::hit
                                                                : fleet::Status::unresolved;
    return row;
}

/// @brief Account for one exhaustive comparison without pruning rounded absolute states.
/// @param count Running pair-slab totals.
/// @param status Retained or excluded outcome.
void account(index::Coverage& count, fleet::Status status) {
    ++count.total;
    ++count.tested;
    switch (status) {
    case fleet::Status::outside:
        ++count.outside;
        break;
    case fleet::Status::hit:
        ++count.hits;
        break;
    case fleet::Status::unresolved:
        ++count.unresolved;
        break;
    case fleet::Status::gap:
        ++count.missing;
        break;
    case fleet::Status::fault:
        ++count.faults;
        break;
    }
}

/// @brief Compare every split interval and pair before moving to the next closed slab.
/// @param plan Validated nominal plan.
/// @param edges Split edges in seconds.
/// @param source Original indices of split slabs.
/// @param paths Complete responses including any interrupted paths.
/// @return Common nominal and perturbed comparison inventory.
rescreen::Result compare(const fleet::Plan& plan, std::vector<double> edges,
                         std::span<const std::size_t> source, std::span<Path> paths) {
    const auto id = *plan.protected_id;
    const auto primary = std::ranges::find(plan.tracks, id, &fleet::Track::id);
    rescreen::Result result{id, {}, std::move(edges), plan.volume, {}, {}};
    std::vector<fleet::Track> others;
    for (const auto& track : plan.tracks)
        if (track.id != id) others.push_back(track);
    std::ranges::sort(others, {}, &fleet::Track::id);
    for (const auto& other : others)
        result.secondary_ids.push_back(other.id);
    for (auto& path : paths) {
        generate(path, *primary, plan.edges_s, result.edges_s, source);
        result.variants.push_back({path.id, path.candidate_id, {}, {}, 0});
    }
    for (std::size_t i = 0; i < source.size(); ++i) {
        const screen::Window interval{result.edges_s[i], result.edges_s[i + 1]};
        for (const auto& other : others) {
            const auto row = evaluate(plan, *primary, other, source[i], i, interval, nullptr);
            account(result.nominal.coverage, row.status);
            if (row.status != fleet::Status::outside) result.nominal.candidates.push_back(row);
            for (std::size_t j = 0; j < paths.size(); ++j) {
                auto& current = result.variants[j];
                const auto& path = paths[j];
                const auto next =
                    i < path.edge ? row
                                  : evaluate(plan, *primary, other, source[i], i, interval, &path);
                account(current.coverage, next.status);
                if (next.status == fleet::Status::outside) continue;
                auto change = rescreen::Change::unconfirmed;
                if (next.status == fleet::Status::hit) {
                    if (row.status == fleet::Status::outside) {
                        ++current.new_hits;
                        change = rescreen::Change::introduced_hit;
                    } else {
                        change = row.status == fleet::Status::hit
                                     ? rescreen::Change::repeated_hit
                                     : rescreen::Change::unknown_history;
                    }
                }
                current.retained.push_back({next, row.status, change});
            }
        }
    }
    return result;
}
} // namespace

std::expected<Study, Failure> scan(const fleet::Plan& plan, std::span<const Candidate> candidates,
                                   std::span<const Deviation> deviations) {
    volatile const double tiny = std::numeric_limits<double>::denorm_min();
    if (std::fegetround() != FE_TONEAREST || !(tiny + tiny > tiny))
        return std::unexpected(Error::unsupported_environment);
    if (!plan.protected_id) return std::unexpected(Error::protected_required);
    if (candidates.empty()) return std::unexpected(Error::no_candidates);
    auto nominal = index::scan(plan);
    if (!nominal) return std::unexpected(nominal.error());

    std::vector<double> edges(plan.edges_s.begin(), plan.edges_s.end());
    auto paths = prepare(edges, candidates, deviations);
    if (!paths) return std::unexpected(paths.error());
    auto source = mapping(plan.edges_s, edges);
    if (source.size() > std::numeric_limits<std::size_t>::max() / (plan.tracks.size() - 1))
        return std::unexpected(fleet::Error::inventory_overflow);
    auto result = compare(plan, std::move(edges), source, *paths);
    return Study{std::move(*nominal), std::move(source), std::move(*paths), std::move(result)};
}
} // namespace conjkit::dispersion
