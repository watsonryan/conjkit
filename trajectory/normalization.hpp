/**
 * @file normalization.hpp
 * @brief Align borrowed SI trajectories on a common grid without duplicating the input catalog.
 * @author Watson
 */
#pragma once
#include <conjkit/trajectory.hpp>
#include "transition_checks.hpp"
#include <algorithm>
#include <bit>
#include <cfenv>
#include <cmath>
#include <limits>
#include <set>
#include <string_view>
#include <type_traits>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "conjkit trajectory normalization requires strict floating point"
#endif

namespace conjkit::trajectory::detail {
/// @brief Verified source and covariance epochs on the same continuous time axis.
struct Block {
    Instant low{};                     ///< Inclusive lower usability edge.
    Instant high{};                    ///< Inclusive upper usability edge.
    std::vector<Instant> state{};      ///< Physical state knots, including interpolation padding.
    std::vector<Instant> covariance{}; ///< Independent covariance knots.
    Profile profile{};                 ///< Effective polynomial family.
};

/// @brief Encode canonical input fields without object padding or host byte order.
class Identity {
  public:
    /// @brief Emit one unsigned integer in network order.
    /// @param n Field value, with signed times converted modulo 2^64.
    void integer(std::uint64_t n) noexcept {
        std::array<std::byte, 8> bytes{};
        for (auto& b : bytes) {
            b = static_cast<std::byte>(n >> 56);
            n <<= 8;
        }
        hash_.update(bytes);
    }
    /// @brief Preserve the exact bits of an SI input or uncertainty.
    /// @param x IEEE binary64 value.
    void real(double x) noexcept { integer(std::bit_cast<std::uint64_t>(x)); }
    /// @brief Emit an unambiguous variable-length field.
    /// @param s Exact bytes including any embedded zeros.
    void text(std::string_view s) noexcept {
        integer(s.size());
        hash_.update(std::as_bytes(std::span(s)));
    }
    /// @brief Append a fixed-length digest.
    /// @param hash Original digest octets in order.
    void append(const digest::Hash& hash) noexcept { hash_.update(std::as_bytes(std::span(hash))); }
    /// @brief Append a TAI epoch.
    /// @param t Absolute time in nanoseconds.
    void epoch(Instant t) noexcept { integer(static_cast<std::uint64_t>(t.tai_ns)); }
    /// @return Snapshot of the accumulated fields.
    digest::Hash finish() const noexcept { return hash_.finish(); }

  private:
    digest::Sha256 hash_{}; ///< Streaming content identity.
};

/// @brief Start the identity with the input convention and common numerical policy.
/// @param req Requested frame, interpolation default and spacing limit.
/// @param revision Versioned identifier of the input convention.
/// @return Prefix shared by the catalog and source identities.
inline Identity prefix(const Request& req, std::string_view revision) {
    Identity hash;
    hash.text(revision);
    hash.integer(static_cast<unsigned>(req.frame));
    hash.integer(static_cast<unsigned>(req.default_profile));
    hash.integer(req.max_spacing.count());
    return hash;
}

/// @brief Read exact TAI epochs and SI Cartesian stencils supplied in memory.
struct NativeReader {
    /// @return Identity that carries no time conversion assumptions.
    /// @param req Requested model and common axes.
    static Identity policy(const Request& req) {
        return prefix(req, "conjkit.trajectory.native.v1:TAI-ns,SI,XYZ,VXYZ");
    }
    /// @return The supplied instant unchanged.
    /// @param t Original source epoch.
    static std::optional<Instant> instant(Instant t) noexcept { return t; }
    /// @return Original state in the common Cartesian basis.
    /// @param sample State at an original knot.
    static const CartesianState& state(const NativeSample& sample) noexcept { return sample.state; }
    /// @return Requested interpolation family or an invalid declaration.
    /// @param s Nonempty source segment.
    static Profile profile(const NativeSegment& s) noexcept {
        return s.profile == Profile::unspecified || s.profile == Profile::linear ||
                       s.profile == Profile::cubic
                   ? s.profile
                   : Profile::invalid;
    }
    /// @brief Record whether the caller explicitly chose the interpolation.
    /// @param s Original segment.
    /// @param[out] arc Destination for the profile declaration.
    static void declaration(const NativeSegment& s, Arc& arc) noexcept {
        arc.declared = s.profile != Profile::unspecified;
    }
    /// @brief Preserve the original declaration even when a default applies.
    /// @param[in,out] hash Identity under construction.
    /// @param s Original segment.
    static void describe_segment(Identity& hash, const NativeSegment& s) {
        hash.integer(static_cast<unsigned>(s.profile));
    }
    /// @brief Native samples have no auxiliary provider fields.
    static void describe_extra(Identity&, const NativeSample&) {}
    /// @brief Bind the supplied origin of a native product without inventing UTC metadata.
    /// @param[in,out] hash Source identity under construction.
    /// @param product Native trajectory and producer metadata.
    static void describe_product(Identity& hash, const NativeProduct& product) {
        hash.integer(product.created.has_value());
        if (product.created) hash.epoch(*product.created);
        hash.text(product.producer);
    }

    /// @brief Bind the supplied source instead of generating a synthetic message.
    /// @param[in,out] track Track with validated temporal support.
    /// @param product Original source and provenance fields.
    static void metadata(Track& track, const NativeProduct& product) {
        track.created = product.created;
        if (!product.producer.empty()) track.producer = digest::sha256(product.producer);
        track.product = track.provenance;
        track.verified = true;
    }
};

/// @brief Bind the product's revision and declared physical coverage.
/// @param reader Source metadata access.
/// @param[in,out] hash Source identity under construction.
/// @param src Original product and the caller's model contract.
void describe(Identity& hash, const auto& src, const auto& reader) {
    hash.integer(src.id);
    hash.integer(src.revision);
    hash.text(src.product.object_id);
    reader.describe_product(hash, src.product);
    hash.integer(src.validity.has_value());
    if (src.validity) {
        hash.epoch(src.validity->earliest());
        hash.epoch(src.validity->latest());
    }
    hash.integer(src.error.has_value());
    if (src.error) {
        hash.real(src.error->position_m);
        hash.integer(src.error->derivative_m.has_value());
        if (src.error->derivative_m) hash.real(*src.error->derivative_m);
    }
    hash.append(src.bounds_provenance);
    hash.integer(src.impulses.size());
    for (auto t : src.impulses)
        hash.epoch(t);
    hash.integer(src.product.segments.size());
}

/// @brief Sorted, deduplicated split instants, retaining only the requested time range.
struct Grid {
    const Request& req;        ///< Requested TAI domain and maximum work.
    std::set<Instant> knots{}; ///< All edges discovered so far.
    /// @brief Bound space before expanding the full track by interval matrix.
    /// @param t Potential split instant.
    /// @return False if another distinct split exceeds the allowed interval count.
    bool insert(Instant t) {
        if (t >= req.begin && t <= req.end) knots.insert(t);
        return knots.empty() || knots.size() - 1 <= req.max_intervals;
    }
};

/// @brief Resolve every original knot before any clipping or interpolation.
/// @tparam T Sample type with UTC or TAI epoch.
/// @param records Records from one source block.
/// @param[in,out] grid Ordered request edges.
/// @param[out] times Verified TAI epochs for this block.
/// @param reader State, time and metadata access for this source.
/// @return Success or the structural time or budget fault.
template <class T>
std::expected<void, Error> axis(const std::vector<T>& records, const auto& reader, Grid& grid,
                                std::vector<Instant>& times) {
    times.reserve(records.size());
    for (const auto& row : records) {
        const auto t = reader.instant(row.epoch);
        if (!t) return std::unexpected(Error::invalid_epoch);
        if (!times.empty() && *t <= times.back()) return std::unexpected(Error::invalid_product);
        if (!grid.insert(*t)) return std::unexpected(Error::interval_limit);
        times.push_back(*t);
    }
    return {};
}

/// @brief Validate decoded support and hash the values actually used by the consumer.
/// @tparam Segment Native or decoded source segment.
/// @param s One original segment.
/// @param b Verified time axes for this segment.
/// @param[in,out] hash Source digest under construction.
/// @param reader State, time and metadata access for this source.
/// @return False for a nonfinite physical state.
template <class Segment>
bool record(const Segment& s, const Block& b, Identity& hash, const auto& reader) {
    hash.integer(static_cast<unsigned>(s.frame));
    hash.epoch(b.low);
    hash.epoch(b.high);
    reader.describe_segment(hash, s);
    hash.integer(static_cast<unsigned>(b.profile));
    hash.integer(s.samples.size());
    for (std::size_t i = 0; i < s.samples.size(); ++i) {
        hash.epoch(b.state[i]);
        const auto& value = reader.state(s.samples[i]);
        for (const auto* values : {&value.position_m, &value.velocity_mps})
            for (double x : *values) {
                if (!std::isfinite(x)) return false;
                hash.real(x);
            }
        reader.describe_extra(hash, s.samples[i]);
    }
    hash.integer(s.covariances.size());
    for (std::size_t i = 0; i < s.covariances.size(); ++i) {
        hash.epoch(b.covariance[i]);
        const auto& knot = s.covariances[i];
        // Tag the position-only encoding outside the frame range. Full-state identities
        // retain the original byte sequence, including explicit velocity zeros.
        constexpr auto position_tag = std::uint64_t{1} << 32;
        const bool reduced = std::holds_alternative<Covariance3>(knot.matrix_si);
        hash.integer(static_cast<unsigned>(knot.frame) | (reduced ? position_tag : 0));
        std::visit(
            [&](const auto& matrix) {
                for (const auto& row : matrix)
                    for (double x : row)
                        hash.real(x);
            },
            knot.matrix_si);
    }
    return true;
}

/// @brief Bind each transition input to the individual source identity.
void describe_boundary(Identity& hash, const Boundary& edge);

/// @brief Resolve one pair of limits before building clipped controls or relative distributions.
/// @param src Source representation contract.
/// @param req Request axes and optional issue output.
/// @param i Index of the later block.
/// @param b Declaration for these original source knots.
/// @param reader State, time and metadata access for this source.
/// @return Frozen per-object evidence or a structural kinematic error.
std::expected<Transition, Error> join(const auto& src, const Request& req, std::size_t i,
                                      const Boundary& b, const auto& reader) {
    const auto& first = src.product.segments[i - 1];
    const auto& second = src.product.segments[i];
    const auto reject = [&](Error reason, double residual = 0., double allowance = 0.) {
        if (req.issue) *req.issue = {src.id, b.epoch, reason, residual, allowance};
        return std::unexpected(reason);
    };
    if (b.frame != req.frame || first.frame != b.frame || second.frame != b.frame ||
        b.kind < BoundaryKind::smooth || b.kind > BoundaryKind::gap ||
        (b.kind != BoundaryKind::impulse && (b.delta_mps || b.jump || b.stochastic_epoch)))
        return reject(Error::invalid_boundary);
    for (double x : {b.velocity_error_mps, b.allowance.position_m2, b.allowance.cross_m2ps,
                     b.allowance.velocity_m2ps2})
        if (!std::isfinite(x) || x < 0.) return reject(Error::invalid_bounds);
    Transition t{src.id, b.epoch, b.kind, Continuity::missing_covariance, {}, b.allowance};
    if (b.kind == BoundaryKind::gap) {
        t.status = Continuity::gap;
        return t;
    }
    if (b.kind == BoundaryKind::estimate_reset) {
        t.status = Continuity::different_history;
        return t;
    }
    const auto& left = reader.state(first.samples.back());
    const auto& right = reader.state(second.samples.front());
    // The two native endpoints have no interpolant roundoff. Each source
    // bound already includes its representation error, counted once per side.
    const double allowance = src.error ? 2. * src.error->position_m : 0.;
    const double residual = detail::jump_residual(left.position_m, right.position_m, {});
    if (!std::isfinite(allowance)) return reject(Error::invalid_bounds);
    if (!(residual <= allowance)) return reject(Error::position_discontinuity, residual, allowance);
    if (b.delta_mps || b.kind != BoundaryKind::impulse) {
        const auto v = detail::jump_residual(left.velocity_mps, right.velocity_mps,
                                             b.delta_mps.value_or(Vec3{}));
        if (!(v <= b.velocity_error_mps))
            return reject(Error::velocity_discontinuity, v, b.velocity_error_mps);
    }
    if (b.before != b.after)
        t.status = Continuity::different_history;
    else if (b.stochastic_epoch)
        t.status = Continuity::missing_model;
    else if (!first.covariances.empty() && !second.covariances.empty()) {
        const auto& l = first.covariances.back();
        const auto& r = second.covariances.front();
        if (l.epoch == first.samples.back().epoch && r.epoch == second.samples.front().epoch &&
            l.frame == b.frame && r.frame == b.frame) {
            const auto* before = std::get_if<Covariance6>(&l.matrix_si);
            const auto* after = std::get_if<Covariance6>(&r.matrix_si);
            if (before && after) t = assess_transition(src.id, b, *before, *after);
        }
    }
    t.delta_checked = b.delta_mps.has_value();
    return t;
}

/// @brief Verify each block independently and retain discontinuities between consecutive blocks.
/// @tparam Product Source representation.
/// @param src Original product and evidence.
/// @param[in,out] grid Union of all relevant TAI instants.
/// @param[out] track Destination for the frozen source identity.
/// @param reader State, time and metadata access for this source.
/// @return Original time axes and profile for each validated block or a structural fault.
template <class Product>
std::expected<std::vector<Block>, Error> prepare(const ProductSource<Product>& src,
                                                 const auto& reader, Grid& grid, Track& track) {
    if (src.product.segments.empty()) return std::unexpected(Error::invalid_product);
    if (src.error) {
        const double p = src.error->position_m, d = src.error->derivative_m.value_or(0.);
        if (!(p >= 0.) || !std::isfinite(p) || !(d >= 0.) || !std::isfinite(d) ||
            src.bounds_provenance == digest::Hash{})
            return std::unexpected(Error::invalid_bounds);
    }
    if (src.validity &&
        (!grid.insert(src.validity->earliest()) || !grid.insert(src.validity->latest())))
        return std::unexpected(Error::interval_limit);
    Identity hash = reader.policy(grid.req);
    describe(hash, src, reader);
    if (!src.impulses.empty() && !src.boundaries.empty())
        return std::unexpected(Error::invalid_boundary);
    hash.integer(src.boundaries.size());
    for (const auto& edge : src.boundaries)
        describe_boundary(hash, edge);
    std::vector<Block> blocks;
    blocks.reserve(src.product.segments.size());
    std::size_t burn = 0;
    std::uint64_t history = 0;
    for (const auto& s : src.product.segments) {
        if (s.samples.empty()) return std::unexpected(Error::invalid_product);
        Block b{};
        b.profile = reader.profile(s);
        if (b.profile == Profile::invalid) return std::unexpected(Error::invalid_product);
        if (b.profile == Profile::unspecified) b.profile = grid.req.default_profile;
        const auto states = axis(s.samples, reader, grid, b.state);
        if (!states) return std::unexpected(states.error());
        for (const auto& knot : s.covariances) {
            if (std::holds_alternative<Covariance3>(knot.matrix_si))
                ++track.position_covariances;
            else
                ++track.state_covariances;
        }
        const auto cov = axis(s.covariances, reader, grid, b.covariance);
        if (!cov) return std::unexpected(cov.error());
        const auto start = b.state.front(), stop = b.state.back();
        if (!blocks.empty()) {
            const auto last = blocks.back().state.back();
            if (start < last) return std::unexpected(Error::invalid_product);
            if (start == last) {
                if (start == stop || blocks.back().state.size() < 2)
                    return std::unexpected(Error::invalid_product);
                Boundary edge{start, BoundaryKind::impulse, grid.req.frame};
                if (!src.boundaries.empty()) {
                    if (burn >= src.boundaries.size() || src.boundaries[burn].epoch != start)
                        return std::unexpected(Error::invalid_boundary);
                    edge = src.boundaries[burn];
                } else if (burn >= src.impulses.size() || src.impulses[burn] != start) {
                    return std::unexpected(Error::invalid_product);
                }
                auto transition = join(src, grid.req, blocks.size(), edge, reader);
                if (!transition) return std::unexpected(transition.error());
                // A continuous source block carries one conditioning history. Consecutive
                // impulse declarations cannot silently replace it between their endpoints.
                if (edge.kind == BoundaryKind::gap || edge.kind == BoundaryKind::estimate_reset)
                    history = 0;
                else if (history && edge.before && edge.before != history)
                    transition->status = Continuity::different_history;
                if (edge.after) history = edge.after;
                track.transitions.push_back(*transition);
                ++burn;
            } else {
                if (burn < src.boundaries.size() && src.boundaries[burn].epoch == start) {
                    if (src.boundaries[burn].kind != BoundaryKind::gap)
                        return std::unexpected(Error::invalid_boundary);
                    ++burn;
                }
                history = 0;
                track.transitions.push_back({src.id, start, BoundaryKind::gap, Continuity::gap});
            }
        }
        const auto lo = reader.instant(s.usable_start.value_or(s.samples.front().epoch));
        const auto hi = reader.instant(s.usable_stop.value_or(s.samples.back().epoch));
        if (!lo || !hi) return std::unexpected(Error::invalid_epoch);
        if (*lo < start || *lo > *hi || *hi > stop ||
            (!b.covariance.empty() && (b.covariance.front() < start || b.covariance.back() > stop)))
            return std::unexpected(Error::invalid_product);
        if (!grid.insert(*lo) || !grid.insert(*hi)) return std::unexpected(Error::interval_limit);
        b.low = *lo;
        b.high = *hi;
        // A clipped bracket can be the only pair inside the requested time window.
        // Retain the neighbors needed by a five-knot stencil without extending coverage.
        const auto begin = std::max(b.low, grid.req.begin);
        const auto end = std::min(b.high, grid.req.end);
        if (begin < end && b.profile == Profile::cubic && b.state.size() >= 5 &&
            b.state == b.covariance && s.frame == grid.req.frame) {
            const auto left = std::upper_bound(b.state.begin(), b.state.end(), begin) - 1;
            const auto right = std::lower_bound(b.state.begin(), b.state.end(), end);
            const auto keep = [&](auto it) {
                const auto i = static_cast<std::size_t>(it - b.state.begin());
                const auto& c = s.covariances[i];
                if (c.frame == s.frame)
                    if (const auto* p = std::get_if<Matrix6>(&c.matrix_si))
                        track.padding.push_back(
                            {blocks.size(), i, {*it, reader.state(s.samples[i])}, *p});
            };
            for (auto it = left - std::min<std::ptrdiff_t>(3, left - b.state.begin()); it < left;
                 ++it)
                keep(it);
            for (auto it = right + 1; it < b.state.end() && it - right <= 3; ++it)
                keep(it);
        }
        if (!record(s, b, hash, reader)) return std::unexpected(Error::invalid_product);
        blocks.push_back(std::move(b));
    }
    if (burn != src.impulses.size() + src.boundaries.size())
        return std::unexpected(Error::invalid_product);
    track.id = src.id;
    track.revision = src.revision;
    track.object_id = src.product.object_id;
    track.validity = src.validity;
    track.bounds_provenance = src.bounds_provenance;
    track.provenance = hash.finish();
    reader.metadata(track, src.product);
    return blocks;
}

/// @brief Compute an unsigned duration without signed overflow.
std::uint64_t elapsed(Instant a, Instant b) noexcept;

/// @brief Construct restricted controls with an outward bound on rounding error.
bool controls(Arc& arc, Instant lo, Instant hi, const std::optional<MotionBounds>& error) noexcept;

/// @brief Locate indices on one verified axis, preserving the original source stencil.
/// @param times Ordered original knots.
/// @param lo Lower edge covered by at least one complete pair.
/// @return Earlier index of the pair containing the interval immediately after lo.
inline std::size_t locate(const std::vector<Instant>& times, Instant lo) noexcept {
    return static_cast<std::size_t>(std::upper_bound(times.begin(), times.end(), lo) -
                                    times.begin() - 1);
}

/// @brief Record original covariance samples independently of geometry interpolation.
/// @param s Source block.
/// @param b Resolved time axes.
/// @param lo Lower request edge.
/// @param hi Upper request edge.
/// @param limit Maximum original pair spacing, in nanoseconds.
/// @param[out] arc Destination for the unclipped covariance stencil.
/// @return Covariance support before any transport or positivity tests.
Status covariance(const auto& s, const Block& b, Instant lo, Instant hi, std::uint64_t limit,
                  Arc& arc) noexcept {
    const auto& axis = b.covariance;
    if (axis.size() < 2 || lo < axis.front() || hi > axis.back()) return Status::missing_covariance;
    const auto i = locate(axis, lo);
    const auto& first = s.covariances[i];
    const auto& last = s.covariances[i + 1];
    arc.covariance = {i, axis[i], axis[i + 1], {first.matrix_si, last.matrix_si}};
    if (first.frame != s.frame || last.frame != s.frame) return Status::unsupported_frame;
    if (elapsed(axis[i], axis[i + 1]) > limit) return Status::spacing_limit;
    const auto symmetric = [](const auto& matrix) {
        for (unsigned r = 0; r < matrix.size(); ++r)
            for (unsigned c = 0; c <= r; ++c)
                if (!std::isfinite(matrix[r][c]) || matrix[r][c] != matrix[c][r]) return false;
        return true;
    };
    for (const auto& sample : arc.covariance.samples)
        if (!std::visit(symmetric, sample)) return Status::invalid_covariance;
    return Status::available;
}

/// @brief Resolve one common-grid interval against the original blocks without crossing a gap.
/// @tparam Product Native or decoded product.
/// @param src Trajectory and caller evidence.
/// @param blocks Verified source time axes.
/// @param req Shared work and interpolation settings.
/// @param lo Lower edge in TAI.
/// @param hi Upper edge in TAI.
/// @param reader Original declaration and Cartesian state access.
/// @return Coverage, original support and bounded restricted coefficients.
template <class Product>
Arc resolve_arc(const ProductSource<Product>& src, const std::vector<Block>& blocks,
                const Request& req, Instant lo, Instant hi, const auto& reader) noexcept {
    Arc arc{};
    arc.impulse_at_start = std::binary_search(src.impulses.begin(), src.impulses.end(), lo);
    const auto boundary = std::ranges::lower_bound(src.boundaries, lo, {}, &Boundary::epoch);
    if (boundary != src.boundaries.end() && boundary->epoch == lo)
        arc.impulse_at_start = boundary->kind != BoundaryKind::smooth;
    const auto found =
        std::lower_bound(blocks.begin(), blocks.end(), hi,
                         [](const Block& b, Instant t) { return b.state.back() < t; });
    if (found == blocks.end() || lo < blocks.front().state.front()) return arc;
    if (lo < found->state.front()) {
        arc.status = Status::gap;
        return arc;
    }
    arc.segment = static_cast<std::size_t>(found - blocks.begin());
    const auto& s = src.product.segments[arc.segment];
    arc.frame = s.frame;
    arc.profile = found->profile;
    reader.declaration(s, arc);
    if (arc.profile == Profile::linear) arc.degree = 1;
    if (arc.profile == Profile::cubic) arc.degree = 3;
    const auto& axis = found->state;
    const auto i = locate(axis, lo);
    arc.state = {
        i, axis[i], axis[i + 1], {reader.state(s.samples[i]), reader.state(s.samples[i + 1])}};
    const auto limit = static_cast<std::uint64_t>(req.max_spacing.count());
    arc.covariance_status = covariance(s, *found, lo, hi, limit, arc);
    if (src.validity && (lo < src.validity->earliest() || hi > src.validity->latest()))
        arc.status = Status::outside_validity;
    else if (lo < found->low || hi > found->high)
        arc.status = Status::outside_usable_window;
    else if (arc.frame != req.frame)
        arc.status = Status::unsupported_frame;
    else if (arc.profile == Profile::unsupported)
        arc.status = Status::unsupported_interpolation;
    else if (elapsed(axis[i], axis[i + 1]) > limit)
        arc.status = Status::spacing_limit;
    else if (!controls(arc, lo, hi, src.error))
        arc.status = Status::arithmetic_range;
    else
        arc.status = Status::available;
    return arc;
}
/// @brief Construct a ledger only after validating source identities and temporal support.
struct Builder {
    /// @brief Traverse borrowed sources in place, retaining only verified axes and final arcs.
    /// @param count Number of objects in caller order.
    /// @param req Common numerical and grid limits.
    /// @param visit Apply an operation to a source and its reader by index.
    /// @param catalog Identity prefix for the complete catalog.
    /// @return A fully owned ledger, or the first structural error.
    static std::expected<Ledger, Error> build(std::size_t count, const Request& req,
                                              const auto& visit, const auto& catalog) {
        volatile const double tiny = std::numeric_limits<double>::denorm_min();
        if (std::fegetround() != FE_TONEAREST || !(tiny + tiny > tiny))
            return std::unexpected(Error::unsupported_environment);
        if (!count || req.begin >= req.end || req.max_spacing.count() <= 0 || !req.max_intervals ||
            (req.frame != Frame::eme2000 && req.frame != Frame::gcrf) ||
            (req.default_profile != Profile::linear && req.default_profile != Profile::cubic))
            return std::unexpected(Error::invalid_request);
        Grid grid{req};
        grid.insert(req.begin);
        grid.insert(req.end);
        for (auto t : req.splits) {
            if (t < req.begin || t > req.end) return std::unexpected(Error::invalid_request);
            if (!grid.insert(t)) return std::unexpected(Error::interval_limit);
        }
        Ledger result;
        result.request_ = req;
        result.request_.issue = nullptr;
        result.tracks_.reserve(count);
        std::vector<std::vector<Block>> timing;
        timing.reserve(count);
        std::set<std::uint64_t> ids;
        std::set<std::string_view> names;
        bool native_only = true;
        for (std::size_t i = 0; i < count; ++i) {
            const auto bind_source =
                [&](const auto& source,
                    const auto& reader) -> std::expected<std::vector<Block>, Error> {
                native_only &= std::is_same_v<std::remove_cvref_t<decltype(source)>, NativeSource>;
                if (!source.id || !source.revision || source.product.object_id.empty() ||
                    !ids.insert(source.id).second || !names.insert(source.product.object_id).second)
                    return std::unexpected(Error::invalid_identity);
                return prepare(source, reader, grid, result.tracks_.emplace_back());
            };
            auto prepared = visit(i, bind_source);
            if (!prepared) return std::unexpected(prepared.error());
            timing.push_back(std::move(*prepared));
        }
        result.edges_.assign(grid.knots.begin(), grid.knots.end());
        auto hash = native_only ? NativeReader::policy(req) : catalog.policy(req);
        hash.integer(req.max_intervals);
        hash.integer(grid.knots.size());
        for (auto t : grid.knots)
            hash.epoch(t);
        hash.integer(count);
        for (std::size_t k = 0; k < count; ++k) {
            auto& track = result.tracks_[k];
            hash.append(track.provenance);
            track.arcs.reserve(result.edges_.size() - 1);
            visit(k, [&](const auto& source, const auto& reader) {
                for (std::size_t i = 1; i < result.edges_.size(); ++i)
                    track.arcs.push_back(resolve_arc(source, timing[k], req, result.edges_[i - 1],
                                                     result.edges_[i], reader));
            });
        }
        result.identity_ = hash.finish();
        if (req.expected_identity && *req.expected_identity != result.identity_)
            return std::unexpected(Error::stale);
        return result;
    }
};
} // namespace conjkit::trajectory::detail
