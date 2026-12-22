/**
 * @file plane_reference.cpp
 * @brief Evaluate one native kernel on each independently projected external unit case.
 * @author Watson
 */
#include <conjkit/elrod.hpp>
#include <conjkit/foster.hpp>

#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

namespace {
/// @brief Write a numerical result or the original typed failure.
/// @tparam Result Expected probability from the selected algorithm.
/// @param value Kernel result.
template <class Result> void emit(const Result& value) {
    if (!value) {
        std::cout << "error." << static_cast<int>(value.error());
    } else if constexpr (requires { value->probability; }) {
        std::cout << value->probability;
    } else {
        std::cout << value->estimate.probability;
    }
}
} // namespace

/// @brief Evaluate projected records supplied on standard input in order.
/// @return Zero on complete output or nonzero on malformed input or output failure.
int main() {
    using namespace conjkit::pc;
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    std::string line;
    unsigned expected = 1;
    while (std::getline(std::cin, line)) {
        std::istringstream source(line);
        unsigned index{};
        std::string method, extra;
        double radius{};
        Plane p{};
        if (!(source >> index >> method >> radius >> p.mean_m[0] >> p.mean_m[1] >> p.xx_m2 >>
              p.xy_m2 >> p.yy_m2) ||
            index != expected++ || (source >> extra))
            return 2;
        std::cout << index << ' ' << method << ' ';
        // Exercise the production policy of each method, including Elrod's NPD-only retry.
        if (method == "elrod") {
            emit(elrod(p, {radius}, {64, 65536}));
        } else if (method == "principal" || method == "adaptive") {
            emit(principal_circle(
                p, {radius},
                {method == "adaptive" ? PrincipalMode::adaptive() : PrincipalMode::fixed(64),
                 true}));
        } else {
            FosterOptions controls{};
            if (method == "square")
                controls.region = FosterRegion::square;
            else if (method == "equal_area")
                controls.region = FosterRegion::equal_area_square;
            else if (method != "circle")
                return 2;
            emit(foster(p, {radius}, controls));
        }
        std::cout << '\n';
    }
    return expected == 1 || !std::cin.eof() || !std::cout;
}
