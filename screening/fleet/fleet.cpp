/**
 * @file fleet.cpp
 * @brief Traverse the exact pair inventory in bounded output pages.
 * @author Watson
 */
#include <conjkit/fleet.hpp>

#include <algorithm>
#include <cmath>
#include <limits>

namespace conjkit::fleet {
namespace {
/// @brief Check all geometry dimensions even when a page contains only data gaps.
/// @param volume Requested fixed screening shape.
/// @return True if all dimensions are positive and finite.
bool valid(const screen::Volume& volume) noexcept {
    if (auto sphere = std::get_if<screen::Sphere>(&volume))
        return sphere->radius_m > 0 && std::isfinite(sphere->radius_m);
    auto box = std::get_if<screen::Box>(&volume);
    const auto& axes =
        box ? box->half_widths_m : std::get_if<screen::Ellipsoid>(&volume)->semi_axes_m;
    return std::all_of(axes.begin(), axes.end(),
                       [](double a) { return a > 0 && std::isfinite(a); });
}

/// @brief Keep the result of every kernel invocation, including a failed invocation.
/// @param a Primary track.
/// @param b Secondary track.
/// @param i Shared time slab index.
/// @param h Slab duration in seconds.
/// @param volume Fixed shape in the tracks’ common axes.
/// @return A record for the pair and slab even if a state is missing.
Record classify(const Track& a, const Track& b, std::size_t i, double h,
                const screen::Volume& volume) noexcept {
    Record row{a.id, b.id, i, Status::gap, {}, {}};
    if (!a.states[i] || !b.states[i]) return row;
    CartesianState state{};
    for (std::size_t j = 0; j < 3; ++j) {
        state.position_m[j] = b.states[i]->position_m[j] - a.states[i]->position_m[j];
        state.velocity_mps[j] = b.states[i]->velocity_mps[j] - a.states[i]->velocity_mps[j];
    }
    if (auto pass = screen::linear(state, h, volume)) {
        row.pass = *pass;
        switch (pass->contact) {
        case screen::Contact::intersects:
            row.status = Status::hit;
            break;
        case screen::Contact::outside:
            row.status = Status::outside;
            break;
        case screen::Contact::unresolved:
            row.status = Status::unresolved;
            break;
        }
    } else {
        row.status = Status::fault;
        row.fault = pass.error();
    }
    return row;
}
} // namespace

std::expected<Page, Error> scan(const Plan& plan, std::size_t cursor,
                                std::span<Record> output) noexcept {
    const auto [times, tracks, volume, primary] = plan;
    if (!valid(volume)) return std::unexpected(Error::invalid_volume);
    if (times.size() < 2) return std::unexpected(Error::invalid_grid);
    const auto slabs = times.size() - 1;
    for (std::size_t i = 0; i < slabs; ++i) {
        const double dt = times[i + 1] - times[i];
        if (!std::isfinite(dt) || dt <= 0) return std::unexpected(Error::invalid_grid);
    }

    const auto n = tracks.size();
    if (n < 2) return std::unexpected(Error::invalid_catalog);
    std::size_t focus = n;
    bool ordered = true;
    for (std::size_t i = 0; i < n; ++i) {
        const auto& track = tracks[i];
        if (!track.id || track.states.size() != slabs)
            return std::unexpected(Error::invalid_catalog);
        if (track.id == primary) focus = i;
        if (i && track.id <= tracks[i - 1].id) ordered = false;
        if (!ordered)
            for (std::size_t j = 0; j < i; ++j)
                if (track.id == tracks[j].id) return std::unexpected(Error::invalid_catalog);
    }
    if (primary && focus == n) return std::unexpected(Error::invalid_catalog);
    // Halve the even factor first so a representable pair count never overflows.
    const std::size_t a = primary ? 1 : (n % 2 ? n : n / 2);
    const std::size_t b = primary ? n - 1 : (n % 2 ? (n - 1) / 2 : n - 1);
    if (std::numeric_limits<std::size_t>::max() / a / b < slabs)
        return std::unexpected(Error::inventory_overflow);
    Page page{};
    page.total = a * b * slabs;
    if (cursor > page.total) return std::unexpected(Error::invalid_cursor);
    if (cursor < page.total && output.empty()) return std::unexpected(Error::no_capacity);
    page.used = std::min(output.size(), page.total - cursor);
    page.next = cursor + page.used;

    // Seek once by whole rows of the upper triangular pair matrix.
    std::size_t pair = cursor / slabs;
    std::size_t first = primary ? focus : 0;
    if (!primary) {
        while (first + 1 < n && pair >= n - first - 1) {
            pair -= n - first - 1;
            ++first;
        }
    }
    std::size_t second = primary ? pair + (pair >= first) : first + 1 + pair;
    std::size_t i = cursor % slabs;
    for (auto& row : output.first(page.used)) {
        row = classify(tracks[first], tracks[second], i, times[i + 1] - times[i], volume);
        switch (row.status) {
        case Status::outside:
            ++page.outside;
            break;
        case Status::hit:
            ++page.hits;
            break;
        case Status::unresolved:
            ++page.unresolved;
            break;
        case Status::gap:
            ++page.missing;
            break;
        case Status::fault:
            ++page.faults;
            break;
        }
        if (++i == slabs) {
            i = 0;
            ++second;
            if (primary && second == first) ++second;
            if (!primary && second == n) second = ++first + 1;
        }
    }
    return page;
}
} // namespace conjkit::fleet
