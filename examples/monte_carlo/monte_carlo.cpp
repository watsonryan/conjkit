/**
 * @file monte_carlo.cpp
 * @brief Compare a fixed-size Gaussian disk sample with the exact centered probability.
 * @author Watson
 */
#include <conjkit/sampling.hpp>

#include <cmath>
#include <iostream>

/// @brief Estimate Pc for a one-meter disk and unit relative variance on each axis.
/// @return Nonzero on a sampling failure or a change in the fixed reference.
int main() {
    using namespace conjkit;
    constexpr sampling::Study plan{.plane = {{0., 0.}, 1., 0., 1.},
                                   .radius_m = 1.,
                                   .seed = 0x123456789abcdef0ULL,
                                   .trials = 8192};
    const auto batch = sampling::disk(plan, 0, plan.trials);
    if (!batch) return 1;
    const auto result = sampling::fixed({batch->count, batch->hits}, .95);
    if (!result) return 2;
    const auto exact = -std::expm1(-.5);
    std::cout << batch->hits << '/' << batch->count << " hits, fraction = " << result->fraction
              << "\n95% central interval = [" << result->central.lower << ", "
              << result->central.upper << "]\nExact Pc = " << exact << '\n';
    // This fixed seed is a reproducibility check. Other samples can miss the true probability.
    return batch->hits != 3273 || result->central.lower > exact || result->central.upper < exact;
}
