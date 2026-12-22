/**
 * @file planes.cpp
 * @brief Evaluate eight distinct projected region and algorithm combinations.
 * @author Watson
 */
#include "record.hpp"
#include <conjkit/elrod.hpp>
#include <conjkit/foster.hpp>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

/// @brief Emit the estimate or a typed failure without substituting another kernel.
/// @tparam Result Expected result of one projected calculation.
/// @param estimate One calculated region.
template <class Result> void emit(const Result& estimate) {
    if (!estimate) {
        std::cout << " error." << static_cast<int>(estimate.error());
        return;
    }
    if constexpr (requires { estimate->probability; })
        std::cout << ' ' << estimate->probability;
    else
        std::cout << ' ' << estimate->estimate.probability;
}

/// @brief Read a batch from standard input, projecting both bodies exactly once per case.
/// @return Nonzero for a malformed record, unusable encounter or I/O error.
int main() {
    using namespace conjkit;
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    std::string line;
    while (std::getline(std::cin, line)) {
        std::istringstream input(line);
        unsigned row{};
        double r{};
        input >> row >> r;
        const auto a = validation::body(input), b = validation::body(input);
        std::string extra;
        if (!input || (input >> extra)) return 2;
        using Range = std::numeric_limits<double>;
        const auto c =
            encounter::prepare(a, b, encounter::Independent{}, {Range::min(), Range::max()});
        if (!c) return 3;
        std::cout << row;
        const auto& p = c->plane;
        emit(pc::disk(p, {r}));
        emit(pc::elrod(p, {r}));
        emit(pc::principal_circle(p, {r}));
        emit(pc::foster(p, {r}, {pc::FosterRegion::circle}));
        emit(pc::principal_square(p, {r}));
        emit(pc::principal_equal_area_square(p, {r}));
        emit(pc::foster(p, {r}, {pc::FosterRegion::square}));
        emit(pc::foster(p, {r}, {pc::FosterRegion::equal_area_square}));
        std::cout << '\n';
    }
    return !std::cin.eof() || !std::cout;
}
