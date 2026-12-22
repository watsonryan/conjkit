/**
 * @file normalization.cpp
 * @brief Normalize native SI trajectories and bind their boundary evidence.
 * @author Watson
 */
#include "normalization.hpp"

namespace conjkit::trajectory {
namespace detail {
/// @brief Bind every transition input independently of sampled state or covariance values.
/// @param[in,out] hash Source identity in progress.
/// @param b Common-axis boundary declaration.
void describe_boundary(Identity& hash, const Boundary& b) {
    hash.epoch(b.epoch);
    hash.integer(static_cast<unsigned>(b.kind));
    hash.integer(static_cast<unsigned>(b.frame));
    hash.integer(b.before);
    hash.integer(b.after);
    hash.integer(b.stochastic_epoch);
    hash.real(b.velocity_error_mps);
    hash.real(b.allowance.position_m2);
    hash.real(b.allowance.cross_m2ps);
    hash.real(b.allowance.velocity_m2ps2);
    hash.integer(b.delta_mps.has_value());
    if (b.delta_mps)
        for (auto x : *b.delta_mps)
            hash.real(x);
    hash.integer(b.jump.has_value());
    if (b.jump) {
        auto matrix = [&](const auto& values) {
            for (const auto& row : values)
                for (double x : row)
                    hash.real(x);
        };
        matrix(b.jump->jacobian);
        matrix(b.jump->mapping);
        matrix(b.jump->noise);
        hash.integer(b.jump->cross.has_value());
        if (b.jump->cross) matrix(*b.jump->cross);
    }
}

} // namespace detail

std::expected<Ledger, Issue> normalize(std::span<const NativeSource> sources, const Request& req) {
    const detail::NativeReader reader;
    return detail::Builder::build(
        sources.size(), req,
        [&](std::size_t i, const auto& action) { return action(sources[i], reader); }, reader);
}

} // namespace conjkit::trajectory
