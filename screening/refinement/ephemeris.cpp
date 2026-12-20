/**
 * @file ephemeris.cpp
 * @brief Build relative cubics on merged OEM sample epochs and usable boundaries.
 * @author Watson
 */
#include <conjkit/ephemeris.hpp>
#include "../../io/src/ephemeris_profile.hpp"

#include <cmath>

namespace conjkit::ephemeris {
namespace {

/**
 * @brief Recheck mutable product fields before relying on ordered, continuous sample blocks.
 * @param product OEM and per-sample offsets in matching order.
 * @return Success or a product or epoch fault.
 */
std::expected<void, Error> validate(Product product) noexcept {
    if (product.oem.segments.empty()) return std::unexpected(Error::invalid_product);
    std::size_t index = 0;
    std::optional<io::Utc> preceding;
    for (const auto& segment : product.oem.segments) {
        const auto begin = segment.usable_start.value_or(segment.start);
        const auto end = segment.usable_stop.value_or(segment.stop);
        if (segment.samples.empty() || segment.samples.front().epoch != segment.start ||
            segment.samples.back().epoch != segment.stop || begin < segment.start ||
            end > segment.stop || begin > end ||
            detail::profile(segment) == detail::Profile::invalid)
            return std::unexpected(Error::invalid_product);
        for (const auto& sample : segment.samples) {
            if (preceding && sample.epoch <= *preceding)
                return std::unexpected(Error::invalid_product);
            if (index >= product.offsets.size() || !sample.epoch.to_tai(product.offsets[index]))
                return std::unexpected(Error::invalid_epoch);
            // A boundary strictly between samples has no offset of its own.
            // Never guess where a UTC offset change occurred within the pair.
            if (preceding)
                for (const auto edge : {begin, end})
                    if (*preceding < edge && edge < sample.epoch &&
                        (product.offsets[index - 1] != product.offsets[index] ||
                         !edge.to_tai(product.offsets[index])))
                        return std::unexpected(Error::invalid_epoch);
            for (std::size_t i = 0; i < 3; ++i) {
                if (!std::isfinite(sample.state.position_m[i]) ||
                    !std::isfinite(sample.state.velocity_m_s[i]))
                    return std::unexpected(Error::invalid_product);
            }
            preceding = sample.epoch;
            ++index;
        }
    }
    if (index != product.offsets.size()) return std::unexpected(Error::invalid_epoch);
    return {};
}

/// @brief Cursor to the next sample or interior usability boundary of a validated product.
struct Cursor {
    Product product;               ///< Source record and offsets.
    std::size_t segment{};         ///< Source segment index.
    std::size_t index{};           ///< Sample index within the current segment.
    std::size_t offset{};          ///< Offset index across all segments.
    std::optional<io::Utc> edge{}; ///< Next usable boundary before the current sample.

    /// @brief Check for the end of the product.
    /// @return True after consuming the last source epoch.
    [[nodiscard]] bool done() const noexcept { return segment == product.oem.segments.size(); }

    /// @brief Locate the active segment.
    /// @return Source block holding the next unconsumed sample.
    [[nodiscard]] const io::Segment& block() const noexcept {
        return product.oem.segments[segment];
    }

    /// @brief Read the next merged-grid label, including an interior boundary if present.
    /// @return UTC label before conversion.
    [[nodiscard]] io::Utc label() const noexcept {
        return edge.value_or(block().samples[index].epoch);
    }

    /// @brief Convert the current validated UTC label.
    /// @return TAI instant at the next merged-grid knot.
    [[nodiscard]] Instant time() const noexcept { return *label().to_tai(product.offsets[offset]); }

    /// @brief Preserve the original interpolation stencil when a usable boundary splits a pair.
    /// @return TAI instant of the later source sample.
    [[nodiscard]] Instant sample_time() const noexcept {
        return *block().samples[index].epoch.to_tai(product.offsets[offset]);
    }

    /// @brief Consume one knot and insert each distinct interior boundary before the next sample.
    void advance() noexcept {
        const auto consumed = label();
        if (!edge) {
            ++offset;
            if (++index == block().samples.size()) {
                ++segment;
                index = 0;
            }
        }
        edge.reset();
        if (!spans()) return;
        for (const auto boundary : {block().usable_start, block().usable_stop})
            if (boundary && consumed < *boundary && *boundary < label()) edge = boundary;
    }

    /// @brief Test the open interval immediately before this knot against the inclusive window.
    /// @return True when the entire interval lies in the usable window.
    [[nodiscard]] bool usable() const noexcept {
        return block().usable_start.value_or(block().start) < label() &&
               label() <= block().usable_stop.value_or(block().stop);
    }

    /// @brief Check for a contiguous pair of bracketing samples.
    /// @return True if both source samples belong to the same block.
    [[nodiscard]] bool spans() const noexcept { return !done() && index > 0; }

    /// @brief Convert the earlier of two bracketing sample epochs.
    /// @return TAI instant preceding the cursor within this block.
    [[nodiscard]] Instant previous_time() const noexcept {
        return *block().samples[index - 1].epoch.to_tai(product.offsets[offset - 1]);
    }
};

/**
 * @brief Emit consecutive intervals after merging distinct UTC labels in chronological order.
 * @param a Primary source cursor.
 * @param b Secondary source cursor.
 * @param[out] rows Caller-owned interval storage.
 * @return Total intervals or a failure invalidating any partial output.
 */
std::expected<std::size_t, Error> schedule(Cursor a, Cursor b, std::span<Interval> rows) noexcept {
    std::optional<Instant> previous;
    std::size_t used = 0;
    while (!a.done() || !b.done()) {
        const bool take_a = b.done() || (!a.done() && a.label() <= b.label());
        const bool take_b = a.done() || (!b.done() && b.label() <= a.label());
        const auto t = take_a ? a.time() : b.time();
        if (take_a && take_b && t != b.time()) return std::unexpected(Error::invalid_epoch);
        if (previous) {
            if (t <= *previous) return std::unexpected(Error::invalid_epoch);
            if (used == rows.size()) return std::unexpected(Error::no_storage);
            rows[used] = {};
            rows[used].begin = *previous;
            rows[used].end = t;
            ++used;
        }
        previous = t;
        if (take_a) a.advance();
        if (take_b) b.advance();
    }
    if (!used) return std::unexpected(Error::no_interval);
    return used;
}

/**
 * @brief Evaluate a source's position and rate at a merged knot within one source pair.
 * @param c Cursor bracketing the knot in a single original segment.
 * @param t TAI instant between those samples inclusive.
 * @return Position and derivative of the active source polynomial at the requested epoch.
 */
io::State evaluate(const Cursor& c, Instant t) noexcept {
    const auto& first = c.block().samples[c.index - 1].state;
    const auto& last = c.block().samples[c.index].state;
    const auto before = t.tai_ns - c.previous_time().tai_ns;
    const auto after = c.sample_time().tai_ns - t.tai_ns;
    const bool linear = detail::profile(c.block()) == detail::Profile::linear;
    if (!linear && before == 0) return first;
    if (!linear && after == 0) return last;
    const bool forward = before <= after;
    const auto& a = forward ? first : last;
    const auto& b = forward ? last : first;
    const double ticks = static_cast<double>(before + after);
    const double u = static_cast<double>(forward ? before : after) / ticks;
    const double h = ticks * (forward ? 1e-9 : -1e-9);
    io::State state{};
    for (std::size_t j = 0; j < 3; ++j) {
        const double delta = b.position_m[j] - a.position_m[j];
        if (linear) {
            // Use the chord derivative even at a supplied knot. The derivatives
            // on opposite sides of that knot can differ.
            state.position_m[j] = std::fma(u, delta, a.position_m[j]);
            state.velocity_m_s[j] = delta / h;
            continue;
        }
        const double v = h * a.velocity_m_s[j], w = h * b.velocity_m_s[j];
        const double quadratic = 3 * delta - 2 * v - w, cubic = v + w - 2 * delta;
        state.position_m[j] =
            std::fma(u, std::fma(u, std::fma(u, cubic, quadratic), v), a.position_m[j]);
        state.velocity_m_s[j] = std::fma(u, std::fma(3 * u, cubic, 2 * quadratic), v) / h;
    }
    return state;
}

/**
 * @brief Form a relative cubic from position and polynomial derivative at each merged knot.
 * @param a Primary source cursor.
 * @param b Secondary source cursor.
 * @param row Closed time interval inside both source pairs.
 * @return Binary64 Bernstein coefficients or no value on arithmetic failure.
 */
std::optional<screen::CubicSegment> motion(const Cursor& a, const Cursor& b,
                                           const Interval& row) noexcept {
    const auto a0 = evaluate(a, row.begin), a1 = evaluate(a, row.end);
    const auto b0 = evaluate(b, row.begin), b1 = evaluate(b, row.end);
    screen::CubicSegment result{};
    result.duration_s = static_cast<double>(row.end.tai_ns - row.begin.tai_ns) * 1e-9;
    const double third = result.duration_s / 3;
    auto& p = result.control_m;
    for (std::size_t i = 0; i < 3; ++i) {
        p[0][i] = b0.position_m[i] - a0.position_m[i];
        p[3][i] = b1.position_m[i] - a1.position_m[i];
        p[1][i] = std::fma(third, b0.velocity_m_s[i] - a0.velocity_m_s[i], p[0][i]);
        p[2][i] = std::fma(-third, b1.velocity_m_s[i] - a1.velocity_m_s[i], p[3][i]);
        for (const auto& point : p)
            if (!std::isfinite(point[i])) return std::nullopt;
    }
    return result;
}

/// @brief Partition one available relative polynomial, preserving any kernel fault.
/// @param volume Centered contact region.
/// @param options Refinement work budget.
/// @param[in,out] row Available motion and destination of the computation.
/// @param[out] cells Remaining storage for chronological partitions.
/// @return Success or a refinement failure.
Status partition(const screen::Volume& volume, screen::RefinementOptions options, Interval& row,
                 std::span<screen::Cell> cells) noexcept {
    const auto result = screen::refine(*row.motion, volume, options, cells);
    if (!result) {
        row.fault = result.error();
        return Status::refinement_failure;
    }
    row.refinement = *result;
    return Status::refined;
}

/**
 * @brief Refine an interval or preserve the reason it could not be partitioned.
 * @param a Primary cursor at the first epoch after the lower boundary.
 * @param b Secondary cursor at the first epoch after the lower boundary.
 * @param volume Fixed contact region.
 * @param options Spacing limit, frame and refinement options.
 * @param[in,out] row Coverage record receiving the motion and refinement diagnostics.
 * @param[out] cells Remaining storage for the current and subsequent intervals.
 * @return Disposition for this interval.
 */
Status process(const Cursor& a, const Cursor& b, const screen::Volume& volume, Options options,
               Interval& row, std::span<screen::Cell> cells) noexcept {
    if (!a.spans()) return b.spans() ? Status::missing_primary : Status::missing_both;
    if (!b.spans()) return Status::missing_secondary;
    if (!a.usable() || !b.usable()) return Status::outside_usable_window;
    for (const auto* c : {&a, &b}) {
        if (c->block().frame != options.frame) return Status::unsupported_frame;
        if (detail::profile(c->block()) == detail::Profile::unsupported)
            return Status::unsupported_interpolation;
        if (c->sample_time().tai_ns - c->previous_time().tai_ns > options.max_spacing.count())
            return Status::spacing_limit;
    }
    row.motion = motion(a, b, row);
    if (!row.motion) return Status::interpolation_failure;
    return partition(volume, options.refinement, row, cells);
}

/// @brief Analyze a single normalized pair without consulting raw UTC labels or covariance knots.
/// @param a Primary original support and restricted controls.
/// @param b Secondary original support and restricted controls.
/// @param volume Contact shape in the shared axes.
/// @param options Refinement budget.
/// @param[in,out] row Current interval and its geometric result.
/// @param[out] cells Remaining storage for chronological partitions.
/// @return Disposition of this interval.
Status process(const trajectory::Arc& a, const trajectory::Arc& b, const screen::Volume& volume,
               screen::RefinementOptions options, Interval& row,
               std::span<screen::Cell> cells) noexcept {
    using S = trajectory::Status;
    const auto missing = [](S status) { return status == S::outside_product || status == S::gap; };
    if (missing(a.status))
        return missing(b.status) ? Status::missing_both : Status::missing_primary;
    if (missing(b.status)) return Status::missing_secondary;
    for (auto status : {a.status, b.status}) {
        switch (status) {
        case S::available:
            break;
        case S::outside_usable_window:
            return Status::outside_usable_window;
        case S::outside_validity:
            return Status::outside_validity;
        case S::spacing_limit:
            return Status::spacing_limit;
        case S::unsupported_frame:
            return Status::unsupported_frame;
        case S::unsupported_interpolation:
            return Status::unsupported_interpolation;
        default:
            return Status::interpolation_failure;
        }
    }
    screen::CubicSegment relative{};
    relative.duration_s = static_cast<double>(row.end.tai_ns - row.begin.tai_ns) / 1.e9;
    for (unsigned i = 0; i < 4; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const double d = b.control_m[i][j] - a.control_m[i][j];
            if (!std::isfinite(d)) return Status::interpolation_failure;
            relative.control_m[i][j] = d;
        }
    row.motion = relative;
    return partition(volume, options, row, cells);
}

/// @brief Keep unavailable and unresolved work visible in either contact adapter.
/// @param[in,out] coverage Aggregate counters.
/// @param row Completed interval record.
void account(Coverage& coverage, const Interval& row) noexcept {
    if (row.refinement) {
        const auto& r = *row.refinement;
        coverage.cells += r.used;
        coverage.unresolved_cells += r.unresolved;
        coverage.limited_cells += r.depth_limited + r.node_limited + r.capacity_limited;
    } else {
        ++coverage.unavailable;
    }
}
} // namespace

/** @brief Process the merged grid in chronological order, retaining gaps and refinement faults. */
std::expected<Coverage, Error> contacts(Product primary, Product secondary,
                                        const screen::Volume& volume, Options options,
                                        std::span<Interval> intervals,
                                        std::span<screen::Cell> cells) noexcept {
    if (primary.oem.object_id.empty() || secondary.oem.object_id.empty() ||
        primary.oem.object_id == secondary.oem.object_id)
        return std::unexpected(Error::invalid_pair);
    if ((options.frame != io::Frame::gcrf && options.frame != io::Frame::eme2000) ||
        options.max_spacing.count() <= 0)
        return std::unexpected(Error::invalid_options);
    for (const auto product : {primary, secondary}) {
        const auto valid = validate(product);
        if (!valid) return std::unexpected(valid.error());
    }
    Cursor a{primary}, b{secondary};
    const auto count = schedule(a, b, intervals);
    if (!count) return std::unexpected(count.error());

    Coverage coverage{*count};
    for (auto& row : intervals.first(*count)) {
        while (!a.done() && a.time() <= row.begin)
            a.advance();
        while (!b.done() && b.time() <= row.begin)
            b.advance();
        row.first_cell = coverage.cells;
        row.status = process(a, b, volume, options, row, cells.subspan(coverage.cells));
        account(coverage, row);
    }
    return coverage;
}

std::expected<Coverage, Error> contacts(const trajectory::Ledger& ledger,
                                        const screen::Volume& volume,
                                        screen::RefinementOptions options,
                                        std::span<Interval> intervals,
                                        std::span<screen::Cell> cells) noexcept {
    const auto tracks = ledger.tracks();
    const auto edges = ledger.edges();
    if (tracks.size() != 2) return std::unexpected(Error::invalid_pair);
    if (edges.size() < 2) return std::unexpected(Error::no_interval);
    const auto count = edges.size() - 1;
    if (intervals.size() < count) return std::unexpected(Error::no_storage);
    Coverage coverage{count};
    coverage.identity = ledger.identity();
    for (std::size_t i = 0; i < count; ++i) {
        auto& row = intervals[i];
        row = {};
        row.begin = edges[i];
        row.end = edges[i + 1];
        row.first_cell = coverage.cells;
        row.status = process(tracks[0].arcs[i], tracks[1].arcs[i], volume, options, row,
                             cells.subspan(coverage.cells));
        account(coverage, row);
    }
    return coverage;
}
} // namespace conjkit::ephemeris
