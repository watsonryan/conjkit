/**
 * @file execution.cpp
 * @brief Evaluate a prepared study and reconcile each attempt before publication.
 * @author Watson
 */
#include "prepared.hpp"
#include <conjkit/errors.hpp>
#include "operations.hpp"
#include "screening/fleet/visit_support.hpp"
#include <algorithm>
#include <cmath>
#include <map>

namespace conjkit::study {
namespace {
/// @brief The estimator produces one typed measurement or the cause of its absence.
using ScalarResult = std::expected<Measurement, Status>;

/// @brief Project a native result into the public scalar without rerunning the method.
/// @param value Successful plane estimate.
/// @return Scalar with its physical meaning.
Measurement plane_measurement(const methods::Value& value) noexcept {
    return std::visit(
        []<class T>(const T& v) -> Measurement {
            if constexpr (std::is_same_v<T, methods::Sample>)
                return SampleFraction{v.fraction};
            else if constexpr (std::is_same_v<T, scaling::Bound>)
                return ProbabilityUpperBound{v.probability_upper};
            else if constexpr (std::is_same_v<T, pc::PrincipalEstimate>)
                return CollisionProbability{v.estimate.probability};
            else
                return CollisionProbability{v.probability};
        },
        value);
}

/// @param row A single attempt, possibly rejected before a plane calculation.
/// @return The native alternative or variant_npos when no plane record exists.
std::size_t plane_kind(const Row& row) noexcept {
    if (!row.plane) return std::variant_npos;
    const auto& result = row.plane->outcome;
    return result ? result->index() : result.error().index();
}

/// @brief Preserve the actual native quantity and all diagnostics.
/// @param[in,out] row Attempt to populate.
/// @param p Local or supplied Gaussian.
/// @param m Resolved method and options.
/// @param budget Total trial allowance.
/// @param[in,out] w Actual consumption across all requests.
/// @return Typed point, bound or sample fraction, or a failed calculation.
ScalarResult plane_row(Row& row, const Plane& p, const Method& m, methods::Budget budget,
                       Workspace& w) {
    auto& r = row.plane.emplace();
    auto done = methods::evaluate(p.moments, HardBodyRadius{p.radius_m}, {&m.request, 1},
                                  {1, budget.max_trials - w.trials}, {&r, 1});
    if (!done) return std::unexpected(Status::calculation_failure);
    w.plane_calls += done->attempted;
    w.trials += done->trials;
    if (!r.outcome) return std::unexpected(Status::calculation_failure);
    const auto result = plane_measurement(*r.outcome);
    if (!std::visit([](auto v) { return v.value >= 0. && v.value <= 1.; }, result))
        return std::unexpected(Status::calculation_failure);
    return result;
}

/// @brief Bracket visit times outward at the original nanosecond scale.
/// @param ledger Frozen exact edges.
/// @param cell First or final cell of the visit.
/// @param upper Select the later endpoint.
/// @return Outward TAI nanoseconds for spans of at most 2^52 nanoseconds.
Instant endpoint(const trajectory::Ledger& ledger, const schedule::Cell& cell, bool upper) {
    const auto a = ledger.edges()[cell.slab], b = ledger.edges()[cell.slab + 1];
    const auto width = static_cast<std::uint64_t>(b.tai_ns) - static_cast<std::uint64_t>(a.tai_ns);
    if (width > (std::uint64_t{1} << 52)) return upper ? b : a;
    const double n = static_cast<double>(width);
    const auto offset = upper ? std::ceil(std::nextafter(n * cell.end_fraction, n))
                              : std::floor(std::nextafter(n * cell.begin_fraction, 0.));
    return Instant{a.tai_ns + static_cast<std::int64_t>(offset)};
}

/// @brief Convert an exact fractional endpoint toward the interior of a contact.
/// @param ledger Frozen integer time grid.
/// @param t Exact slab and dyadic fraction.
/// @param first True to round a lower bound upward, false to round an upper bound downward.
/// @return Inner integer TAI time or no witness on unsupported slab widths.
std::optional<Instant> inner_endpoint(const trajectory::Ledger& ledger, schedule::detail::Point t,
                                      bool first) {
    const auto a = ledger.edges()[t.first], b = ledger.edges()[t.first + 1];
    const auto width = static_cast<std::uint64_t>(b.tai_ns) - static_cast<std::uint64_t>(a.tai_ns);
    if (width > (std::uint64_t{1} << 52)) return {};
    const double n = static_cast<double>(width);
    const double offset = n * t.second;
    auto rounded = first ? std::ceil(offset) : std::floor(offset);
    if (rounded == offset) {
        // The rounded product can land on an integer on the wrong side of the true limit.
        const double residual = std::fma(n, t.second, -offset);
        if (first && residual > 0.) ++rounded;
        if (!first && residual < 0.) --rounded;
    }
    return Instant{a.tai_ns + static_cast<std::int64_t>(rounded)};
}

/// @brief Retain original time support and every detected visit, regardless of covariance.
/// @param[in,out] g Output geometry.
/// @param c Requested volume and tolerance.
/// @param ledger Two normalized tracks.
/// @param[in,out] w Actual screening count.
void screen_pair(Geometry& g, const Campaign& c, const trajectory::Ledger& ledger, Workspace& w) {
    const screen::Sphere sphere{c.screen_m};
    const std::vector<std::optional<schedule::Sweep>> shapes(ledger.edges().size() - 1,
                                                             schedule::Sweep{sphere, sphere});
    ++w.geometry_calls;
    const auto scan =
        orbital_fleet::scan({ledger, shapes, digest::sha256("conjkit.study.sphere.v1"),
                             c.refinement, ledger.tracks().front().id});
    if (!scan || scan->pairs.size() != 1) {
        g.status = Status::unresolved_geometry;
        return;
    }
    const auto& pair = scan->pairs.front();
    const auto& detail = pair.detail;
    if (!scan->classified() || detail.limited)
        g.status = detail.unavailable ? Status::missing_state : Status::unresolved_geometry;
    for (const auto& track : ledger.tracks())
        for (const auto& t : track.transitions)
            if (t.epoch > c.window.begin && t.epoch < c.window.end && !t.compatible() &&
                t.status != trajectory::Continuity::missing_covariance)
                g.status = Status::invalid_transition;
    for (const auto& v : detail.visits) {
        const auto min = orbital_fleet::minimum(pair, ledger, g.visits.size());
        g.visits.push_back({endpoint(ledger, detail.cells[v.first_cell], false),
                            endpoint(ledger, detail.cells[v.end_cell - 1], true), v.confirmed,
                            min});
        const auto core = schedule::detail::interior(detail, v.first_cell, v.end_cell, true);
        if (!core) {
            if (g.status == Status::computed) g.status = Status::unresolved_geometry;
            continue;
        }
        // The compact study format has no impulse side identifier. Withhold ambiguous
        // matches at such an edge. Detailed rescreening compares both incident sides.
        bool impulse = false;
        for (auto i = v.first_cell; i < v.end_cell; ++i) {
            const auto& cell = detail.cells[i];
            impulse |= (cell.begin_fraction == 0. && detail.boundaries[cell.slab].impulse) ||
                       (cell.end_fraction == 1. && detail.boundaries[cell.slab + 1].impulse);
        }
        const auto begin = inner_endpoint(ledger, core->begin, true);
        const auto end = inner_endpoint(ledger, core->end, false);
        if (!impulse && begin && end && *begin <= *end)
            g.visits.back().inside = VisitSupport{*begin, *end};
    }
}

/// @brief Support local diagnostics only at an actual common state and uncertainty knot.
/// @param ledger Frozen pair.
/// @param v One continuous, confirmed visit.
/// @param radius Combined physical radius.
/// @return Projected input when the knot is a verified nominal closest approach.
std::optional<Plane> project(const trajectory::Ledger& ledger, const Visit& v, double radius) {
    if (!v.minimum || !v.confirmed) return {};
    const auto edges = ledger.edges();
    const auto it = std::ranges::lower_bound(edges, v.minimum->earliest());
    if (it == edges.end() || *it > v.minimum->latest() || it + 1 == edges.end() ||
        *(it + 1) <= v.minimum->latest())
        return {};
    const auto k = static_cast<std::size_t>(it - edges.begin());
    std::array<encounter::Object, 2> object{};
    for (unsigned n = 0; n < 2; ++n) {
        const auto& arc = ledger.tracks()[n].arcs[k];
        if (arc.status != trajectory::Status::available ||
            arc.covariance_status != trajectory::Status::available ||
            arc.profile != trajectory::Profile::cubic || arc.state.begin != *it ||
            arc.covariance.begin != *it || arc.impulse_at_start)
            return {};
        auto& x = object[n];
        x.epoch = *it;
        x.frame = arc.frame == io::Frame::gcrf ? encounter::Frame::gcrf : encounter::Frame::eme2000;
        x.basis = encounter::Basis::inertial;
        x.state = arc.state.samples[0];
        x.covariance_m2 = position_block(arc.covariance.samples[0]);
    }
    const auto p = encounter::prepare(object[0], object[1], encounter::Independent{}, {1.e-12, 0.});
    if (!p || p->offset_s != 0.) return {};
    return Plane{p->plane, radius};
}

} // namespace

void associate(Geometry& next, const Geometry& parent) {
    next.associated = false;
    next.introduced = next.removed = 0;
    const auto eligible = [](const Geometry& g) {
        if (g.status != Status::computed) return false;
        const Visit* previous = nullptr;
        for (const auto& v : g.visits) {
            if (!v.confirmed || v.end < v.begin ||
                (previous && (v.begin < previous->begin || v.end < previous->end)))
                return false;
            if (v.inside && (v.inside->begin < v.begin || v.inside->end > v.end ||
                             v.inside->end < v.inside->begin))
                return false;
            previous = &v;
        }
        return true;
    };
    if (!eligible(next) || !eligible(parent)) return;
    std::vector<unsigned> matches(parent.visits.size());
    std::size_t introduced = 0, first = 0;
    for (const auto& v : next.visits) {
        while (first < parent.visits.size() && parent.visits[first].end < v.begin)
            ++first;
        unsigned count = 0;
        for (auto j = first; j < parent.visits.size() && parent.visits[j].begin <= v.end; ++j) {
            const auto& u = parent.visits[j];
            if (++matches[j] > 1 || ++count > 1 || !u.inside || !v.inside ||
                u.inside->end < v.inside->begin || v.inside->end < u.inside->begin)
                return;
        }
        if (!count) ++introduced;
    }
    next.associated = true;
    next.introduced = introduced;
    next.removed = std::ranges::count(matches, 0u);
}

namespace {
/// @brief Preserve count-only semantics and each interval even if a different interval failed.
/// @param[in,out] row Current obligation.
/// @param c Campaign controls.
/// @param ledger Normalized source support.
/// @param method Request with its own budget.
/// @param[in,out] w Executed method counters.
/// @return Full-window expected entries or the cause of the missing total.
ScalarResult rate(Row& row, const Campaign& c, const trajectory::Ledger& ledger,
                  const Method& method, Workspace& w) {
    ephemeris_pc::Options options{.max_spacing = c.window.max_spacing,
                                  .max_intervals = c.window.max_intervals,
                                  .integration = method.integration};
    if (method.orbital)
        options.orbital = ephemeris_pc::Orbital{.tail_sigma = 0., .conditioning = *method.orbital};
    ++w.rate_calls;
    auto result = ephemeris_pc::evaluate(ledger, HardBodyRadius{c.radius_m},
                                         encounter::Independent{}, options);
    if (!result) return std::unexpected(Status::rate_failure);
    auto& report = row.history.emplace(std::move(*result));
    row.intervals = report.segments.size();
    row.missing = report.unavailable;
    if (report.total && std::isfinite(report.total->nc) && report.total->nc >= 0.)
        return ExpectedEntryCount{report.total->nc};
    auto status = Status::rate_failure;
    for (const auto& segment : report.segments) {
        if (segment.status == ephemeris_pc::Status::missing_covariance)
            status = Status::missing_covariance;
        if (segment.status == ephemeris_pc::Status::missing_velocity_covariance)
            status = Status::missing_velocity_covariance;
        for (const auto state : segment.geometry_status)
            if (state != trajectory::Status::available) status = Status::missing_state;
    }
    for (const auto& t : report.transitions)
        if (!t.compatible() && t.status != trajectory::Continuity::missing_covariance)
            status = Status::invalid_transition;
    return std::unexpected(status);
}

/// @brief Check ordered attempts as they arrive, without keeping any completed history.
class Inventory {
  public:
    /// @brief Bind a fixed request order to the coverage established by the first pass.
    /// @param prepared Original requests and pair inventory.
    /// @param geometry Geometry in duty order.
    Inventory(const PreparedStudy& prepared, std::span<const Geometry> geometry)
        : spec_(prepared.spec()), coverage_(geometry) {
        const auto duties = prepared.duties();
        if (geometry.size() != duties.size() ||
            std::holds_alternative<Campaign>(spec_.source) == duties.empty())
            return;
        for (std::size_t i = 0; i < geometry.size(); ++i) {
            const auto& g = geometry[i];
            if (g.duty != i) return;
            if (g.status != Status::computed || (!duties[i].parent.empty() && !g.associated))
                ++report_.incomplete;
        }
        valid_ = true;
    }

    /// @brief Match one row and advance the independent inventory cursor.
    /// @param row Completed method attempt before storage.
    /// @return False for an unexpected key or missing native outcome.
    bool accept(const Row& row) {
        if (!next() || row.duty != duty_ || row.ordinal != ordinal_ ||
            row.visit != (local_ ? std::optional(visit_) : std::nullopt))
            return false;
        const auto& method = spec_.methods[ordinal_];
        const bool computed = row.status() == Status::computed;
        if (!row.history && (row.intervals || row.missing)) return false;
        if (detail::specialized(spec_)) {
            if (row.plane || row.history || (computed && !row.specialized)) return false;
            if (row.specialized &&
                computed != std::visit([](const auto& result) { return result.has_value(); },
                                       *row.specialized))
                return false;
        } else {
            if (row.quantity() != quantity_ || row.specialized) return false;
            if (quantity_ == Quantity::expected_inward_entries) {
                if (row.plane) return false;
                if (computed &&
                    (!row.history || !row.history->total ||
                     row.measurement() != Measurement{ExpectedEntryCount{row.history->total->nc}}))
                    return false;
                if (row.history && (row.intervals != row.history->segments.size() ||
                                    row.missing != row.history->unavailable))
                    return false;
            } else {
                if (row.history || (computed && !row.plane)) return false;
                if (row.plane && (row.plane->request != method.request ||
                                  row.plane->outcome.has_value() != computed))
                    return false;
                if (computed && row.measurement() != plane_measurement(*row.plane->outcome))
                    return false;
            }
        }
        ++report_.attempts;
        if (spec_.methods[ordinal_].required) {
            ++report_.expected;
            if (row.status() != Status::computed) ++report_.incomplete;
        }
        ++visit_;
        return true;
    }

    /// @return True if the final attempt exhausted all required and optional keys.
    bool finished() { return !next() && valid_; }
    /// @return Coverage and attempt counts computed during reconciliation.
    const StreamSummary& report() const noexcept { return report_; }

  private:
    /// @brief Skip local requests for pairs with no visits and advance past exhausted methods.
    /// @return True when another attempt is due.
    bool next() {
        if (!valid_) return false;
        while (duty_ < (coverage_.empty() ? 1 : coverage_.size())) {
            if (ordinal_ == spec_.methods.size()) {
                ++duty_;
                ordinal_ = 0;
                continue;
            }
            const auto contract = spec_.methods[ordinal_].contract(
                coverage_.empty() ? methods::Source::plane : methods::Source::campaign);
            if (!contract) {
                valid_ = false;
                return false;
            }
            quantity_ = contract->quantity;
            local_ = contract->local();
            if (visit_ < (local_ ? coverage_[duty_].visits.size() : 1)) return true;
            ++ordinal_;
            visit_ = 0;
        }
        return false;
    }

    const StudySpec& spec_;              ///< Prepared source and request order.
    std::span<const Geometry> coverage_; ///< Retained visits from the first pass.
    StreamSummary report_{};             ///< Completed attempts and outstanding work.
    std::size_t duty_{};                 ///< Current pair.
    std::size_t ordinal_{};              ///< Current method.
    std::size_t visit_{};                ///< Attempts already accepted for the current method.
    bool local_{};                       ///< The current method requires one row per visit.
    Quantity quantity_{};                ///< Declared quantity for this request.
    bool valid_{};                       ///< The supplied geometry matches the duty roster.
};

/// @brief In-memory output adapter for execute(), including the original callback.
struct Collector final : ResultWriter {
    /// @brief Retain the callback only during this execution.
    /// @param callback Optional observer that may reject a row.
    explicit Collector(const ResultSink& callback) : sink(callback) {}
    bool stage(Row&& row, const Visit*) override {
        if (sink && !sink(row)) return false;
        output.rows.push_back(std::move(row));
        return true;
    }
    bool commit(const StreamSummary& summary, std::vector<Geometry>&& geometry,
                const Workspace&) override {
        output.geometry = std::move(geometry);
        output.expected = summary.expected;
        output.incomplete = summary.incomplete;
        return true;
    }
    void rollback() noexcept override { output = {}; }
    const ResultSink& sink; ///< Optional observer.
    RunSummary output;      ///< Rows and geometry owned by the caller after commit.
};
} // namespace

bool RunSummary::reconciles(const PreparedStudy& prepared) const noexcept {
    const auto& spec = prepared.spec();
    if (origin_.lock().get() != &spec || rows.size() != attempts_) return false;
    Inventory check(prepared, geometry);
    for (const auto& row : rows) {
        if (row.ordinal >= spec.methods.size() || row.attempt_ != check.report().attempts ||
            row.request_.lock().get() != &spec.methods[row.ordinal] ||
            row.had_history_ != row.history.has_value() || row.plane_kind_ != plane_kind(row) ||
            row.native_ != row.specialized || !check.accept(row))
            return false;
    }
    return check.finished() && check.report().expected == expected &&
           check.report().incomplete == incomplete;
}

/// @brief Two-stage executor with no mutable global or retained caller buffers.
struct Executor {
    /// @brief Bind the collected result without retaining a potentially large campaign.
    /// @param prepared Immutable preparation whose copies share an identity.
    /// @param[out] result In-memory collector, including runs with no local minima.
    static void bind_origin(const PreparedStudy& prepared, RunSummary& result) noexcept {
        result.origin_ = std::shared_ptr<const StudySpec>(prepared.data_, &prepared.spec());
        result.attempts_ = result.rows.size();
        const auto& methods = prepared.spec().methods;
        std::size_t attempt = 0;
        for (auto& row : result.rows) {
            row.request_ = std::shared_ptr<const Method>(prepared.data_, &methods[row.ordinal]);
            row.attempt_ = attempt++;
            row.plane_kind_ = plane_kind(row);
            row.had_history_ = row.history.has_value();
            row.native_ = row.specialized;
        }
    }

    /// @brief Freeze geometry-dependent ordinals before running any estimators.
    /// @param prepared Immutable preparation.
    /// @param[in,out] w Per-worker counters.
    /// @param writer Staged output transaction.
    /// @return Reconciled work counters or the first transaction failure.
    static Result<StreamSummary> run(const PreparedStudy& prepared, Workspace& w,
                                     ResultWriter& writer) {
        const auto& data = *prepared.data_;
        std::vector<Geometry> geometry;
        geometry.reserve(data.duties.size());
        const auto& spec = data.spec;
        const auto* c = std::get_if<Campaign>(&spec.source);
        // Geometry fixes the local inventory first. Recreate a single bounded pair view per
        // duty in the second pass and check that the original support identity is unchanged.
        std::optional<trajectory::Ledger> current;
        std::optional<std::size_t> active;
        const auto bind = [&](std::size_t i) {
            if (active == i) return true;
            current.reset();
            const auto& ref = data.pairs.at(i);
            auto ledger = detail::pair_view(*c, *ref.primary, *ref.secondary);
            if (!ledger || ledger->identity() != ref.support) return false;
            ++w.pair_views;
            active = i;
            current.emplace(std::move(*ledger));
            return true;
        };
        std::map<std::tuple<std::string, std::string, std::string>, std::size_t> index;
        for (std::size_t i = 0; i < data.duties.size(); ++i) {
            const auto& d = data.duties[i];
            auto& g = geometry.emplace_back();
            g.duty = i;
            g.status = data.status[i];
            if (g.status == Status::computed) {
                if (!bind(i)) return std::unexpected(Error::inconsistent_inventory);
                screen_pair(g, *c, *current, w);
            }
            if (!d.parent.empty()) {
                const auto parent = index.find({d.parent, d.primary, d.secondary});
                if (parent == index.end()) return std::unexpected(Error::inconsistent_inventory);
                associate(g, geometry[parent->second]);
            }
            if (!index.emplace(std::tuple{d.scenario, d.primary, d.secondary}, i).second)
                return std::unexpected(Error::inconsistent_inventory);
        }
        Inventory inventory(prepared, geometry);
        const auto source = c ? methods::Source::campaign : methods::Source::plane;
        for (std::size_t i = 0; i < (c ? data.duties.size() : 1u); ++i) {
            for (std::size_t j = 0; j < spec.methods.size(); ++j) {
                const auto& m = spec.methods[j];
                // A reference identity has no registered entry and is never dispatched.
                const auto* e = methods::describe(m.request.method);
                const auto contract = *m.contract(source);
                const auto count = contract.local() ? geometry[i].visits.size() : 1u;
                for (std::size_t v = 0; v < count; ++v) {
                    const Visit* visit = contract.local() ? &geometry[i].visits[v] : nullptr;
                    Row r;
                    r.duty = i;
                    r.ordinal = j;
                    if (visit) r.visit = v;
                    const auto record = [&](ScalarResult result) {
                        if (result)
                            r.result_ = *result;
                        else
                            r.result_ = Row::NonScalar{result.error(), contract.quantity};
                    };
                    if (m.reference)
                        record(std::unexpected(Status::reference_only));
                    else if (detail::specialized(spec))
                        r.result_ =
                            Row::NonScalar{detail::dispatch(spec, *e, r, w, data.hall_input.get()),
                                           Quantity::native_result};
                    else if (!contract.supported)
                        record(std::unexpected(Status::unsupported_method));
                    else if (!c)
                        record(plane_row(r, std::get<Plane>(spec.source), m, spec.budget, w));
                    else if (data.status[i] != Status::computed)
                        record(std::unexpected(data.status[i]));
                    else if (c->dependence != Dependence::independent)
                        record(std::unexpected(Status::unsupported_dependence));
                    else if (!bind(i))
                        return std::unexpected(Error::inconsistent_inventory);
                    else if (!visit)
                        record(rate(r, *c, *current, m, w));
                    else if (auto p = project(*current, *visit, c->radius_m))
                        record(plane_row(r, *p, m, spec.budget, w));
                    else
                        record(std::unexpected(visit->minimum ? Status::unavailable_plane
                                                              : Status::unresolved_minimum));
                    if (r.status() == Status::computed && e && e->is_disk()) {
                        r.disk_method_ = e->method;
                        r.scope_ = detail::point_scope(prepared, r, visit);
                    }
                    if (!inventory.accept(r)) return std::unexpected(Error::inconsistent_inventory);
                    if (!writer.stage(std::move(r), visit))
                        return std::unexpected(Error::sink_failure);
                }
            }
        }
        if (!inventory.finished()) return std::unexpected(Error::inconsistent_inventory);
        if (!writer.commit(inventory.report(), std::move(geometry), w))
            return std::unexpected(Error::sink_failure);
        return inventory.report();
    }
};

Result<StreamSummary> execute_streaming(const PreparedStudy& prepared, Workspace& w,
                                        ResultWriter& writer) {
    w = {};
    try {
        auto result = Executor::run(prepared, w, writer);
        if (!result) writer.rollback();
        return result;
    } catch (...) {
        writer.rollback();
        throw;
    }
}

Result<RunSummary> execute(const PreparedStudy& prepared, Workspace& w, const ResultSink& sink) {
    Collector writer(sink);
    const auto report = execute_streaming(prepared, w, writer);
    if (!report) return error_of(report);
    Executor::bind_origin(prepared, writer.output);
    return std::move(writer.output);
}
} // namespace conjkit::study
