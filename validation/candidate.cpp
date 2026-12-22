/**
 * @file candidate.cpp
 * @brief Run the ground encounter and disk kernels on verified fixture records.
 * @author Watson
 */
#include "record.hpp"
#include <conjkit/pc.hpp>

#include <expected>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <string_view>

namespace {
namespace enc = conjkit::encounter;
namespace pc = conjkit::pc;

/// @brief Emit complete geometry even when the disk computation has failed.
/// @param offset Applied time shift in seconds.
/// @param speed Relative speed in meters per second.
/// @param miss Selected separation in meters.
/// @param p Geometry supplied to the disk estimator.
/// @param estimate Estimated probability or typed disk error.
void output(double offset, double speed, double miss, const pc::Plane& p,
            const std::expected<pc::Estimate, pc::Error>& estimate) {
    const auto outcome = estimate ? (estimate->rounded_one ? "rounded_one" : "ok")
                                  : pc::error_name(estimate.error());
    std::cout << outcome << ' ' << offset << ' ' << speed << ' ' << miss << ' ' << p.mean_m[0]
              << ' ' << p.mean_m[1] << ' ' << p.xx_m2 << ' ' << p.xy_m2 << ' ' << p.yy_m2;
    if (estimate) {
        std::cout << ' ' << estimate->sigma_m[0] << ' ' << estimate->sigma_m[1] << ' '
                  << estimate->evaluations << ' ' << estimate->refinement_delta << ' '
                  << estimate->probability;
    }
    std::cout << '\n';
}

/**
 * @brief Evaluate a forced analytic stage under independent position errors.
 * @param line One sheet row, combined radius in meters and two bodies in SI.
 * @return True if a complete success or typed failure was emitted for this request.
 */
bool evaluate(const std::string& line) {
    std::istringstream input(line);
    unsigned row{};
    double radius{};
    input >> row >> radius;
    const auto primary = conjkit::validation::body(input);
    const auto secondary = conjkit::validation::body(input);
    std::string extra;
    if (!input || row < 2 || row > 54 || (input >> extra)) return false;

    // The forced study deliberately bypasses mission applicability limits.
    using Range = std::numeric_limits<double>;
    constexpr enc::Limits limits{Range::min(), Range::max()};
    std::cout << row << " native ";
    const auto prepared = enc::prepare(primary, secondary, enc::Independent{}, limits);
    if (!prepared) {
        std::cout << enc::error_name(prepared.error()) << '\n';
        return true;
    }
    output(prepared->offset_s, prepared->speed_mps, prepared->miss_m, prepared->plane,
           pc::disk(prepared->plane, {radius}));
    return true;
}
} // namespace

/**
 * @brief Evaluate each row independently and emit round-trip numeric diagnostics.
 * @param argc Argument count including program name.
 * @param argv Program name and optional explicit native protocol label.
 * @return Zero for a complete response, two for malformed input or four for I/O failure.
 */
int main(int argc, char* argv[]) {
    if (argc > 2 || (argc == 2 && std::string_view(argv[1]) != "native")) {
        std::cerr << "Usage: conjkit_candidate [native]\n";
        return 2;
    }
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    std::string line;
    while (std::getline(std::cin, line)) {
        if (!evaluate(line)) return 2;
    }
    return std::cin.eof() && std::cout.flush() ? 0 : 4;
}
