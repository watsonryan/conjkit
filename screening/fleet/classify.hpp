/**
 * @file classify.hpp
 * @brief Classify one slab after checking the catalog, volume and time grid.
 * @author Watson
 */
#pragma once
#include <conjkit/fleet.hpp>

namespace conjkit::fleet::detail {
/// @brief Keep the result of every kernel invocation, including a failed invocation.
/// @param a Primary track.
/// @param b Secondary track.
/// @param i Shared time slab index.
/// @param h Slab duration in seconds.
/// @param volume Fixed shape in the tracks’ common axes.
/// @return A record for the pair and slab even if a state is missing.
inline Record classify(const Track& a, const Track& b, std::size_t i, double h,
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
} // namespace conjkit::fleet::detail
