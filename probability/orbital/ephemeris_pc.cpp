/**
 * @file ephemeris_pc.cpp
 * @brief Traverse sampled tracks and normalized ledgers, retaining every interval and coverage gap.
 * @author Watson
 */
#include "ephemeris_interval.hpp"
#include "ephemeris_support.hpp"
#include <conjkit/io/trajectory.hpp>

#include <algorithm>
#include <cmath>
#include <utility>
#include <variant>

namespace conjkit::ephemeris_pc {
namespace {
using detail::elapsed;
using detail::step;
using trajectory::Profile;

/// @brief Largest exact integer nanosecond span admitted for binary64 interpolation.
constexpr std::uint64_t largest_step = 1ULL << 53;

/**
 * @brief Require an ordered grid before any interval evaluation.
 * @param track Track to inspect.
 * @return True for at least two strictly increasing timestamps.
 */
bool ordered(Track track) noexcept {
    if (track.samples.size() < 2) return false;
    for (std::size_t i = 1; i < track.samples.size(); ++i)
        if (track.samples[i - 1].epoch >= track.samples[i].epoch) return false;
    return true;
}

/**
 * @brief Locate the first sample strictly after the current edge.
 * @param track Ordered source ephemeris.
 * @param t Current merged time.
 * @return Index of the next knot, or the sample count at the right end.
 */
std::size_t next(Track track, Instant t) noexcept {
    const auto after =
        std::upper_bound(track.samples.begin(), track.samples.end(), t,
                         [](Instant epoch, const Sample& sample) { return epoch < sample.epoch; });
    return static_cast<std::size_t>(after - track.samples.begin());
}

/**
 * @brief Evaluate one merged interval or explain why it is unavailable.
 * @param primary First track.
 * @param i Index of the next primary knot.
 * @param secondary Second track.
 * @param j Index of the next secondary knot.
 * @param radius Combined radius in meters.
 * @param options Source and work limits.
 * @param[in,out] s Requested segment, populated with any history or fault.
 * @return Coverage status for this segment.
 */
Status analyze(Track primary, std::size_t i, Track secondary, std::size_t j, double radius,
               const Options& options, Segment& s) {
    const bool p = i > 0 && i < primary.samples.size(), q = j > 0 && j < secondary.samples.size();
    if (!p) return q ? Status::missing_primary : Status::missing_both;
    if (!q) return Status::missing_secondary;
    if (primary.samples[i].gap_before) return Status::gap_primary;
    if (secondary.samples[j].gap_before) return Status::gap_secondary;
    const auto limit = static_cast<std::uint64_t>(options.max_spacing.count());
    if (elapsed(primary.samples[i - 1].epoch, primary.samples[i].epoch) > limit ||
        elapsed(secondary.samples[j - 1].epoch, secondary.samples[j].epoch) > limit)
        return Status::spacing_limit;
    const auto a = step(primary, i, s), b = step(secondary, j, s);
    if (!options.orbital) return detail::integrate_sampled({a, a}, {b, b}, radius, options, s);
    if (auto issue = detail::covariance_issue(
            a, b, options.transport, s, options.orbital->conditioning == rates::Conditioning::cara))
        return *issue;
    auto result = detail::orbital_history(primary, i, secondary, j, radius, options, s);
    if (!result) {
        s.fault = result.error();
        return Status::rate_failure;
    }
    s.history = std::move(*result);
    return Status::integrated;
}

/// @brief Validate controls shared by both sampled and ledger-backed studies.
/// @param radius_m Combined hard-body radius in meters.
/// @param options Requested physical and numerical controls.
/// @return True for a consistent study.
bool valid(double radius_m, const Options& options) noexcept {
    if (!(radius_m > 0) || !std::isfinite(radius_m) || options.max_spacing.count() <= 0 ||
        static_cast<std::uint64_t>(options.max_spacing.count()) > largest_step ||
        !rates::valid(options.integration))
        return false;
    if (options.orbital &&
        (!(options.orbital->mu_m3_s2 > 0) || !std::isfinite(options.orbital->mu_m3_s2) ||
         !(options.orbital->tail_sigma == 0. ||
           (options.orbital->tail_sigma >= 6. && options.orbital->tail_sigma <= 32.)) ||
         (options.orbital->conditioning != rates::Conditioning::cara &&
          options.orbital->conditioning != rates::Conditioning::strict) ||
         !options.orbital->iterations))
        return false;
    return options.transport == Transport::sampled ||
           (!options.orbital && (options.transport == Transport::ballistic ||
                                 options.transport == Transport::position_only));
}

/// @brief Include every requested segment while keeping incomplete evidence separate.
/// @param primary Ordered primary samples.
/// @param secondary Ordered secondary samples.
/// @param window Explicit closed analysis interval.
/// @param radius_m Combined radius in meters.
/// @param options Interpolation and integration settings.
/// @return Complete segment inventory or a structural error.
std::expected<Report, Error> analyze_window(Track primary, Track secondary, TcaWindow window,
                                            double radius_m, Options options) {
    if (!primary.object || !secondary.object || primary.object == secondary.object)
        return std::unexpected(Error::invalid_pair);
    if (primary.frame != secondary.frame ||
        (primary.frame != encounter::Frame::gcrf && primary.frame != encounter::Frame::eme2000))
        return std::unexpected(Error::invalid_frame);
    if (!ordered(primary) || !ordered(secondary)) return std::unexpected(Error::invalid_track);
    if (!valid(radius_m, options) || window.earliest() >= window.latest())
        return std::unexpected(Error::invalid_options);
    Report result{};
    result.primary = primary.object;
    result.secondary = secondary.object;
    result.radius_m = radius_m;
    result.transport = options.transport;
    for (auto t = window.earliest(); t < window.latest();) {
        if (result.segments.size() >= options.max_intervals)
            return std::unexpected(Error::interval_limit);
        const auto i = next(primary, t), j = next(secondary, t);
        auto& segment = result.segments.emplace_back();
        segment.begin = t;
        segment.end = window.latest();
        if (i < primary.samples.size())
            segment.end = std::min(segment.end, primary.samples[i].epoch);
        if (j < secondary.samples.size())
            segment.end = std::min(segment.end, secondary.samples[j].epoch);
        segment.status = analyze(primary, i, secondary, j, radius_m, options, segment);
        t = segment.end;
    }
    return detail::aggregate(std::move(result), options);
}

/// @brief Split a Cartesian covariance into its original blocks.
/// @param epoch Original sample epoch.
/// @param state Unmodified nominal state.
/// @param matrix Position covariance or full state covariance.
/// @return A sample with the same covariance dimensions as the source.
Sample original(Instant epoch, const CartesianState& state,
                const CartesianCovariance& matrix) noexcept {
    Sample sample{epoch, state, position_block(matrix)};
    if (const auto* full = std::get_if<Covariance6>(&matrix)) {
        sample.velocity.emplace();
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j) {
                sample.velocity->cross_m2ps[i][j] = (*full)[i + 3][j];
                sample.velocity->marginal_m2ps2[i][j] = (*full)[i + 3][j + 3];
            }
    }
    return sample;
}

/// @brief Recover one original pair of independent supports from a normalized arc.
/// @param arc Supported state and covariance brackets in Cartesian SI units.
/// @param covariance Select covariance times instead of state times.
/// @return The two original samples, without inserting new observations.
std::array<Sample, 2> bracket(const trajectory::Arc& arc, bool covariance) noexcept {
    std::array<Sample, 2> samples{};
    for (unsigned k = 0; k < 2; ++k) {
        const auto& state = arc.state.samples[k];
        const auto& matrix = arc.covariance.samples[k];
        const auto t = covariance ? (k ? arc.covariance.end : arc.covariance.begin)
                                  : (k ? arc.state.end : arc.state.begin);
        samples[k] = original(t, state, matrix);
    }
    return samples;
}

/// @brief Collect co-temporal original anchors for the separate five-point orbital model.
struct Anchors {
    std::vector<Sample> knots{};      ///< Original synchronized samples, with source breaks marked.
    std::vector<std::size_t> right{}; ///< Later knot for each ledger interval. Zero if unsupported.
};

/// @brief Preserve original orbital stencils on the merged domain, excluding synthetic anchors.
/// @param source Original source arcs in ledger order.
/// @return Source support suitable for orbital interpolation.
Anchors anchors(const trajectory::Track& source) {
    Anchors result;
    // Consume only consecutive original knots from the same source segment. Anchor
    // construction still checks the original step lengths and all explicit breaks.
    const auto pad = [&](std::size_t segment, std::size_t index) -> const trajectory::Padding* {
        const auto it = std::ranges::lower_bound(
            source.padding, std::pair{segment, index}, {},
            [](const auto& row) { return std::pair{row.segment, row.index}; });
        if (it == source.padding.end() || it->segment != segment || it->index != index)
            return nullptr;
        return &*it;
    };
    const auto append = [&](const trajectory::Padding& p) {
        result.knots.push_back(original(p.sample.epoch, p.sample.state, p.covariance));
    };
    result.right.resize(source.arcs.size());
    for (std::size_t k = 0; k < source.arcs.size(); ++k) {
        const auto& a = source.arcs[k];
        if (a.status != trajectory::Status::available ||
            a.covariance_status != trajectory::Status::available || a.declared ||
            a.profile != Profile::cubic || a.state.begin != a.covariance.begin ||
            a.state.end != a.covariance.end)
            continue;
        const bool connected = k && result.right[k - 1] && !a.impulse_at_start &&
                               a.segment == source.arcs[k - 1].segment;
        if (connected && a.state.first == source.arcs[k - 1].state.first) {
            result.right[k] = result.right[k - 1];
            continue;
        }
        auto pair = bracket(a, false);
        if (!connected || result.knots.back().epoch != pair.front().epoch) {
            auto left = a.state.first;
            while (left && pad(a.segment, left - 1))
                --left;
            const auto start = result.knots.size();
            for (; left < a.state.first; ++left)
                append(*pad(a.segment, left));
            result.knots.push_back(pair.front());
            result.knots[start].gap_before = true;
        }
        result.right[k] = result.knots.size();
        result.knots.push_back(pair.back());
        for (auto index = a.state.first + 2;; ++index) {
            const auto* next = pad(a.segment, index);
            if (!next) break;
            append(*next);
        }
    }
    return result;
}

/// @brief Preserve both source dispositions while assigning the affected cell one primary reason.
/// @param status State or covariance coverage.
/// @param first True for the primary track.
/// @return Cell disposition when one of the two sources is unavailable.
Status unavailable(trajectory::Status status, bool first) noexcept {
    using S = trajectory::Status;
    switch (status) {
    case S::unsupported_interpolation:
        return Status::unsupported_interpolation;
    case S::unsupported_frame:
        return Status::unsupported_frame;
    case S::missing_covariance:
        return Status::missing_covariance;
    case S::spacing_limit:
        return Status::spacing_limit;
    case S::gap:
        return first ? Status::gap_primary : Status::gap_secondary;
    case S::outside_product:
    case S::outside_usable_window:
    case S::outside_validity:
        return first ? Status::missing_primary : Status::missing_secondary;
    default:
        return Status::invalid_sample;
    }
}

/// @brief Process one normalized cell with independently clipped state and covariance axes.
/// @param ledger Shared original brackets.
/// @param stencil Optional synchronized orbital anchors.
/// @param k Index of this cell's lower time edge.
/// @param radius Combined hard-body radius in meters.
/// @param options Physical and numerical settings.
/// @param[in,out] s Segment with finalized coverage and optional numerical evidence.
/// @return One integration or coverage outcome.
Status cell(const trajectory::Ledger& ledger, const std::array<Anchors, 2>& stencil, std::size_t k,
            double radius, const Options& options, Segment& s) {
    const auto& first = ledger.tracks()[0];
    const auto& second = ledger.tracks()[1];
    const auto& a = first.arcs[k];
    const auto& b = second.arcs[k];
    s.geometry_status = {a.status, b.status};
    s.covariance_status = {a.covariance_status, b.covariance_status};
    // Preserve a usable source's dimension diagnostic even when the other track has a gap.
    const auto mismatch = [&](const trajectory::Arc& arc) {
        if (arc.covariance_status != trajectory::Status::available) return false;
        const bool full = options.transport != Transport::position_only;
        return std::ranges::any_of(arc.covariance.samples, [full](const auto& matrix) {
            return std::holds_alternative<Covariance6>(matrix) != full;
        });
    };
    s.covariance_mismatch = {mismatch(a), mismatch(b)};
    for (const auto& pair : {s.geometry_status, s.covariance_status}) {
        if (pair[0] != trajectory::Status::available) {
            const auto fault = unavailable(pair[0], true);
            if (fault == Status::missing_primary &&
                unavailable(pair[1], false) == Status::missing_secondary)
                return Status::missing_both;
            return fault;
        }
        if (pair[1] != trajectory::Status::available) return unavailable(pair[1], false);
    }
    const auto frame = ledger.request().frame == io::Frame::eme2000 ? encounter::Frame::eme2000
                                                                    : encounter::Frame::gcrf;
    if (options.orbital) {
        if (s.covariance_mismatch[0] || s.covariance_mismatch[1])
            return Status::missing_velocity_covariance;
        const auto i = stencil[0].right[k], j = stencil[1].right[k];
        if (!i || !j) return Status::unsupported_interpolation;
        return analyze({first.id, frame, stencil[0].knots}, i, {second.id, frame, stencil[1].knots},
                       j, radius, options, s);
    }
    const auto ma = bracket(a, false), mb = bracket(b, false);
    const auto ca = bracket(a, true), cb = bracket(b, true);
    const auto x = step({first.id, frame, ma}, 1, s, a.profile),
               y = step({second.id, frame, mb}, 1, s, b.profile);
    const auto u = step({first.id, frame, ca}, 1, s), v = step({second.id, frame, cb}, 1, s);
    return detail::integrate_sampled({x, u}, {y, v}, radius, options, s);
}
} // namespace

std::expected<Report, Error> evaluate(Track primary, Track secondary, TcaWindow window,
                                      double radius_m, encounter::Independent, Options options) {
    return analyze_window(primary, secondary, window, radius_m, options);
}

std::expected<Report, Error> evaluate(Track primary, Track secondary, double radius_m,
                                      encounter::Independent independent, Options options) {
    if (!ordered(primary) || !ordered(secondary)) return std::unexpected(Error::invalid_track);
    const auto start = std::max(primary.samples.front().epoch, secondary.samples.front().epoch);
    const auto stop = std::min(primary.samples.back().epoch, secondary.samples.back().epoch);
    auto window = TcaWindow::between(start, stop);
    if (!window || start == stop) return std::unexpected(Error::invalid_track);
    return evaluate(primary, secondary, *window, radius_m, independent, options);
}

std::expected<Report, Error> evaluate(const trajectory::Ledger& ledger, double radius_m,
                                      encounter::Independent, Options options) {
    if (ledger.tracks().size() != 2) return std::unexpected(Error::invalid_pair);
    if (!valid(radius_m, options) || options.max_spacing != ledger.request().max_spacing)
        return std::unexpected(Error::invalid_options);
    const auto edges = ledger.edges();
    if (edges.size() < 2) return std::unexpected(Error::invalid_track);
    if (edges.size() - 1 > options.max_intervals) return std::unexpected(Error::interval_limit);
    Report result{};
    result.identity = ledger.identity();
    result.primary = ledger.tracks()[0].id;
    result.secondary = ledger.tracks()[1].id;
    result.transport = options.transport;
    result.radius_m = radius_m;
    result.segments.reserve(edges.size() - 1);
    std::array<Anchors, 2> stencil;
    if (options.orbital)
        for (unsigned i = 0; i < 2; ++i)
            stencil[i] = anchors(ledger.tracks()[i]);
    for (std::size_t i = 0; i + 1 < edges.size(); ++i) {
        auto& segment = result.segments.emplace_back();
        segment.begin = edges[i];
        segment.end = edges[i + 1];
        segment.status = cell(ledger, stencil, i, radius_m, options, segment);
    }
    for (const auto& track : ledger.tracks()) {
        for (const auto& edge : track.transitions) {
            if (edge.epoch <= edges.front() || edge.epoch >= edges.back()) continue;
            const auto pos = std::ranges::lower_bound(edges, edge.epoch);
            const auto index = static_cast<std::size_t>(pos - edges.begin());
            result.segments[index].joins.push_back(edge);
            result.transitions.push_back(edge);
        }
    }
    return detail::aggregate(std::move(result), options);
}

std::expected<Report, Error> evaluate(const io::Oem& primary, const io::Oem& secondary,
                                      io::OffsetTable offsets, double radius_m,
                                      encounter::Independent independent, Options options,
                                      std::uint64_t primary_id, std::uint64_t secondary_id) {
    if (primary.object_id.empty() || secondary.object_id.empty() ||
        primary.object_id == secondary.object_id || !primary_id || !secondary_id ||
        primary_id == secondary_id)
        return std::unexpected(Error::invalid_pair);
    if (!valid(radius_m, options)) return std::unexpected(Error::invalid_options);
    if (primary.segments.empty() || secondary.segments.empty())
        return std::unexpected(Error::invalid_track);
    const auto frame = primary.segments.front().frame;
    if (frame != io::Frame::eme2000 && frame != io::Frame::gcrf)
        return std::unexpected(Error::invalid_frame);
    trajectory::Request request{};
    request.max_spacing = options.max_spacing;
    request.max_intervals = options.max_intervals;
    request.frame = frame;
    for (const auto* product : {&primary, &secondary}) {
        for (const auto& segment : product->segments) {
            if (segment.frame != frame) return std::unexpected(Error::invalid_frame);
            for (const auto& c : segment.covariances)
                if (c.frame != frame) return std::unexpected(Error::invalid_frame);
        }
        const auto& first = product->segments.front();
        const auto& last = product->segments.back();
        const auto lo = io::resolve(first.usable_start.value_or(first.start), offsets);
        const auto hi = io::resolve(last.usable_stop.value_or(last.stop), offsets);
        if (!lo || !hi) return std::unexpected(Error::invalid_utc);
        request.begin = product == &primary ? *lo : std::max(request.begin, *lo);
        request.end = product == &primary ? *hi : std::min(request.end, *hi);
    }
    if (request.begin >= request.end) return std::unexpected(Error::invalid_track);
    const std::array sources{trajectory::Source{primary, primary_id, 1},
                             trajectory::Source{secondary, secondary_id, 1}};
    auto ledger = trajectory::normalize(sources, offsets, request);
    if (!ledger) {
        using E = trajectory::Error;
        if (ledger.error() == E::invalid_epoch) return std::unexpected(Error::invalid_utc);
        if (ledger.error() == E::interval_limit) return std::unexpected(Error::interval_limit);
        if (ledger.error() == E::unsupported_environment)
            return std::unexpected(Error::numerical_range);
        return std::unexpected(Error::invalid_track);
    }
    return evaluate(*ledger, radius_m, independent, options);
}
} // namespace conjkit::ephemeris_pc
