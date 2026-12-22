/**
 * @file oem_ephemeris_pc.cpp
 * @brief Normalize two decoded ephemerides on their common usable window and evaluate them.
 * @author Watson
 */
#include <conjkit/io/ephemeris_pc.hpp>

#include <algorithm>
#include <array>

namespace conjkit::ephemeris_pc {
std::expected<Report, Error> evaluate(const io::Oem& primary, const io::Oem& secondary,
                                      io::OffsetTable offsets, HardBodyRadius radius,
                                      encounter::Independent independent, Options options,
                                      std::uint64_t primary_id, std::uint64_t secondary_id) {
    const double radius_m = radius.meters;
    if (primary.object_id.empty() || secondary.object_id.empty() ||
        primary.object_id == secondary.object_id || !primary_id || !secondary_id ||
        primary_id == secondary_id)
        return std::unexpected(Error::invalid_pair);
    if (!valid(radius, options)) return std::unexpected(Error::invalid_options);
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
    return evaluate(*ledger, radius, independent, options);
}
} // namespace conjkit::ephemeris_pc
