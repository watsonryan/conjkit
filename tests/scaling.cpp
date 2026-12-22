/**
 * @file scaling.cpp
 * @brief Verify ordered covariance studies, dilution evidence and the analytic envelope.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/scaling.hpp>

#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numbers>

namespace {
using namespace conjkit::scaling;
namespace pc = conjkit::pc;
/// @brief Isotropic covariance with a 3 m standard deviation.
constexpr pc::Plane centered{{0., 0.}, 9., 0., 9.};
/// @brief Nonfinite value for malformed input tests.
constexpr double invalid = std::numeric_limits<double>::quiet_NaN();

/**
 * @brief Compare positive estimates against an analytic result.
 * @param x Computed probability.
 * @param expected Reference probability.
 * @return True when relative error is below the test tolerance.
 */
bool near(double x, double expected) {
    return std::abs(x - expected) <= 4.e-14 * expected;
}

/// @brief Compare all rows with Rayleigh CDF values, including a tie at the sampled peak.
void isotropic() {
    constexpr std::array factors{4., .25, 1., .25};
    std::array<Sample, 5> rows{};
    rows[4].multiplier = 42.;
    static_assert(noexcept(sweep(centered, {3.}, factors, rows)));
    const auto result = sweep(centered, {3.}, factors, rows);
    CHECK(result && result->used == factors.size() && result->failed == 0);
    CHECK(result && result->sampled_peak == 1);
    CHECK(result && result->nominal && near(result->nominal->probability, -std::expm1(-.5)));
    CHECK(result && result->dilution == Dilution::larger_on_shrinking);
    for (std::size_t i = 0; i < factors.size(); ++i) {
        CHECK(rows[i].multiplier == factors[i]);
        CHECK(rows[i].estimate &&
              near(rows[i].estimate->probability, -std::expm1(-.5 / factors[i])));
        CHECK(rows[i].estimate && rows[i].estimate->sigma_m[0] == 3. * std::sqrt(factors[i]));
    }
    CHECK(rows[4].multiplier == 42.);
}

/// @brief Distinguish baseline, peak of the sampled rows and partial evidence.
void samples() {
    const pc::Plane distant{{5., 0.}, 1., 0., 1.};
    std::array<Sample, 6> rows{};
    auto r = sweep(distant, {1.}, std::array{.25, .5}, rows);
    CHECK(r && r->nominal && r->sampled_peak == 1 && rows[1].estimate &&
          r->nominal->probability > rows[1].estimate->probability);
    CHECK(r && r->dilution == Dilution::no_sampled_increase);
    r = sweep(distant, {1.}, std::array{1., 4., 8., 12., 16., 64.}, rows);
    CHECK(r && r->sampled_peak == 3 && r->dilution == Dilution::inconclusive);

    const pc::Plane correlated{{5., -3.}, 4., -1., 2.};
    r = sweep(correlated, {1.}, std::array{.5, 1., 2.}, rows);
    const auto direct = pc::disk({{5., -3.}, 8., -2., 4.}, {1.});
    CHECK(r && direct && rows[2].estimate && direct->probability == rows[2].estimate->probability);
    CHECK(r && r->nominal && rows[1].estimate &&
          r->nominal->probability == rows[1].estimate->probability);

    // An unavailable nominal estimate must not erase an evaluable alternate scale.
    r = sweep({{200., 0.}, 1., 0., 1.}, {1.}, std::array{1., 40'000.}, rows);
    CHECK(r && !r->nominal && r->failed == 1 && r->sampled_peak == 1 && rows[1].estimate);
    CHECK(r && r->dilution == Dilution::inconclusive && !rows[0].estimate &&
          rows[0].estimate.error() == pc::Error::numerical_range);
}

/// @brief Check malformed requests, unavailable rows and preservation of caller storage.
void failures_and_limits() {
    constexpr double tiny = std::numeric_limits<double>::denorm_min();
    constexpr double big = std::numeric_limits<double>::max();
    std::array<Sample, 8> rows{};
    rows[0].multiplier = 71.;
    auto r = sweep(centered, {3.}, {}, rows);
    CHECK(!r && r.error() == Error::empty_request);
    r = sweep(centered, {3.}, std::array{1., 2.}, std::span{rows}.first(1));
    CHECK(!r && r.error() == Error::insufficient_storage && rows[0].multiplier == 71.);
    r = sweep(
        centered, {3.},
        std::array{0., -1., invalid, std::numeric_limits<double>::infinity(), big, tiny, 4., .25},
        rows);
    CHECK(r && r->used == 8 && r->failed == 6 && r->sampled_peak == 7);
    CHECK(r && r->dilution == Dilution::larger_on_shrinking);
    for (std::size_t i = 0; i < 4; ++i)
        CHECK(!rows[i].estimate && rows[i].estimate.error() == pc::Error::invalid_input);
    for (std::size_t i = 4; i < 6; ++i)
        CHECK(!rows[i].estimate && rows[i].estimate.error() == pc::Error::numerical_range);
    CHECK(std::isnan(rows[2].multiplier));
    r = sweep(centered, {3.}, std::array{0., -1.}, rows);
    CHECK(r && r->failed == 2 && !r->sampled_peak && r->nominal);
    r = sweep(centered, {0.}, std::array{1., 2.}, rows);
    CHECK(r && !r->nominal && r->failed == 2 && !r->sampled_peak);
    r = sweep({{0., 0.}, 1., 1., 1.}, {1.}, std::array{1., 2.}, rows);
    CHECK(r && !r->nominal && r->failed == 2 && !r->sampled_peak);
    CHECK(!rows[1].estimate && rows[1].estimate.error() == pc::Error::not_positive_definite);

    CHECK(!global_bound(centered, {0.}));
    CHECK(!global_bound({{invalid, 0.}, 1., 0., 1.}, {1.}));
    CHECK(!global_bound({{5., 0.}, 1., 2., 1.}, {1.}));
    CHECK(!global_bound({{5., 0.}, 1., .5, .25}, {1.}));
    CHECK(!global_bound({{5., 0.}, 1., 0., 0.}, {1.}));
    CHECK(!global_bound({{5., 0.}, 1., invalid, 1.}, {1.}));
    const int current = std::fegetround();
    if (current != -1 && std::fesetround(FE_DOWNWARD) == 0) {
        CHECK(!global_bound(centered, {1.}));
        CHECK(!sweep(centered, {1.}, std::array{1.}, rows));
        CHECK(std::fesetround(current) == 0);
    }
}

/// @brief Check closed-form limits, invariant covariance scaling, and extreme radius ratios.
void analytic_bounds() {
    static_assert(noexcept(global_bound(centered, {3.})));
    auto limit = global_bound(centered, {3.});
    CHECK(limit && limit->probability_upper == 1. && limit->source == BoundSource::unit);
    limit = global_bound({{1., 0.}, 4., -1., 2.}, {1.});
    CHECK(limit && limit->probability_upper == .5 && limit->source == BoundSource::half_space);
    limit = global_bound({{0., 1.125}, 1., 0., 1.}, {1.});
    CHECK(limit && limit->probability_upper == .5);
    limit = global_bound({{3., 4.}, 1., 0., 1.}, {1.});
    const double exact = 1. / (16. * std::numbers::e);
    CHECK(limit && limit->source == BoundSource::density && limit->probability_upper >= exact &&
          near(limit->probability_upper, exact));
    for (double k : {0x1p-800, 1., 0x1p800}) {
        const double ref = 5. / (16. * std::numbers::e * std::sqrt(7.));
        limit = global_bound({{5., 0.}, 4. * k, -k, 2. * k}, {1.});
        CHECK(limit && limit->probability_upper >= ref && near(limit->probability_upper, ref));
        limit = global_bound({{0., -5. * k}, 2., 1., 4.}, {k});
        CHECK(limit && limit->probability_upper >= ref && near(limit->probability_upper, ref));
    }
    limit = global_bound({{0x1p800, 0.}, 1., 0., 1.}, {0x1p-800});
    CHECK(limit && limit->probability_upper > 0. && limit->probability_upper < 1.e-300);
}

/// @brief Cross-check sampled estimates at several offsets, shapes and covariance multipliers.
void compare_with_disk() {
    constexpr std::array factors{.125, .25, .5, 1., 2., 4., 16., 64., 256., 1024.};
    std::array<Sample, factors.size()> rows{};
    for (double offset : {0., .25, 1., 1.125, 2., 5., 20.})
        for (double xy : {-1., 0., 1.}) {
            pc::Plane plane{{offset, .25 * offset}, 4., xy, 2.};
            const auto bound = global_bound(plane, {1.});
            const auto r = sweep(plane, {1.}, factors, rows);
            CHECK(bound && r && r->sampled_peak);
            for (const auto& row : rows)
                if (row.estimate)
                    CHECK(bound && row.estimate->probability <= bound->probability_upper);
        }
}
} // namespace

/**
 * @brief Run scale study tests.
 * @return Zero if all checks passed.
 */
int main() {
    isotropic();
    samples();
    failures_and_limits();
    analytic_bounds();
    compare_with_disk();
    return finish();
}
