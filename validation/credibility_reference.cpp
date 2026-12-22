/**
 * @file credibility_reference.cpp
 * @brief Evaluate generated SI principal planes and a sampled three-dimensional overlap series.
 * @author Watson
 */
#include <conjkit/credibility.hpp>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

namespace {
namespace c = conjkit::credibility;

/// @brief Read one time, state and three covariance blocks in row-major order.
/// @param src Whitespace-delimited input with velocity rows in the cross block.
/// @param sample Destination for the time and Gaussian.
/// @return True on a complete record.
bool read_sample(std::istream& src, c::Sample& sample) {
    auto& g = sample.state;
    src >> sample.time_s;
    for (auto& x : g.mean.position_m)
        src >> x;
    for (auto& x : g.mean.velocity_mps)
        src >> x;
    for (auto* block : {&g.position_m2, &g.velocity_position_m2ps, &g.velocity_m2ps2})
        for (auto& row : *block)
            for (auto& x : row)
                src >> x;
    return static_cast<bool>(src);
}
} // namespace

/// @brief Read independent disk cases and one unit-radius history from two input files.
/// @param argc Argument count including the executable name.
/// @param argv Program name, plane file and overlap series file.
/// @return Zero after emitting all disk scores, sphere scores and the sampled maximum.
int main(int argc, char** argv) {
    if (argc != 3) return 2;
    std::ifstream planes(argv[1]), history(argv[2]);
    if (!planes || !history) return 2;
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    unsigned count = 0;
    while ((planes >> std::ws) && !planes.eof()) {
        double radius, x, y, sx, sy;
        if (!(planes >> radius >> x >> y >> sx >> sy) || !(sx > 0 && sy > 0)) return 2;
        auto result = c::disk({{x, y}, sx * sx, 0., sy * sy}, {radius});
        if (!result) return 1;
        std::cout << result->uc << '\n';
        ++count;
    }
    std::vector<c::Sample> samples;
    while ((history >> std::ws) && !history.eof()) {
        if (samples.size() >= c::Options{}.max_samples ||
            !read_sample(history, samples.emplace_back()))
            return 2;
    }
    if (!count || !planes.eof() || !history.eof() || samples.empty()) return 2;
    auto result = c::maximum(samples, {1.});
    if (!result) return 1;
    for (const auto& sample : result->samples)
        std::cout << sample.uc << '\n';
    std::cout << result->max_uc << '\n';
    return std::cout ? 0 : 1;
}
