/**
 * @file beta_quantiles.cpp
 * @brief Independent high-precision inverse beta quantiles for central confidence limits.
 * @author Watson
 */
#include <boost/math/special_functions/beta.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <iostream>
#include <iomanip>
#include <set>
#include <cmath>
#include <cstdint>
/// @brief Check the 51 completed worksheet rows by inverting the incomplete beta function.
/// @return One for an endpoint mismatch, two for invalid input or missing worksheet rows.
int main() {
    using Real = boost::multiprecision::cpp_dec_float_50;
    const Real cut = Real(1 - (1 + .9999) / 2);
    std::uint64_t n{}, x{};
    int row = 0;
    double lo{}, hi{};
    int checks = 0, failures = 0;
    double worst = 0;
    std::set<int> seen;
    while (std::cin >> row) {
        if (!(std::cin >> x >> n >> lo >> hi) || row < 2 || row > 54 || row == 41 || row == 42 ||
            !seen.insert(row).second || x == 0 || x >= n || !(0 < lo && lo < hi && hi < 1))
            return 2;
        const Real left = boost::math::ibeta_inv(Real(x), Real(n - x + 1), cut);
        const Real right = boost::math::ibetac_inv(Real(x + 1), Real(n - x), cut);
        for (bool lower : {true, false}) {
            const auto bound = lower ? lo : hi;
            const auto inward = std::nextafter(bound, lower ? 1. : 0.);
            const auto expected = lower ? left : right;
            bool ok = lower ? Real(bound) <= expected && Real(inward) > expected
                            : Real(bound) >= expected && Real(inward) < expected;
            ++checks;
            if (!ok) ++failures;
            worst = std::max(worst, double(abs(expected - bound) / expected));
            std::cout << std::setprecision(50) << row << ' ' << (lower ? "lo" : "hi") << ' '
                      << bound << ' ' << expected << ' ' << ok << std::endl;
        }
    }
    std::cout << "checks=" << checks << " failures=" << failures << " max_relative=" << worst
              << '\n';
    if (!std::cin.eof() || checks != 102) return 2;
    return failures != 0;
}
