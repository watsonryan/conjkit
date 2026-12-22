/**
 * @file sampling.cpp
 * @brief Exercise one-sided binomial limits and independent scheduling of trial ranges.
 * @author Watson
 */
#include <conjkit/sampling.hpp>
#include "reporting/check.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace {
using namespace conjkit::sampling;

/// Fixed seed exercises the high and low words of the stream key.
constexpr std::uint64_t seed = 0x123456789abcdef0ULL;
/// Gaussian study with a unit disk and unit marginal variances.
constexpr Study unit{{{0., 0.}, 1., 0., 1.}, 1., seed, 8192};
/// Disk study with correlated Gaussian coordinates.
constexpr Study correlated{{{0.25, -0.75}, 4., 1., 0.5}, 1., seed, 8192};
/// Invalid floating-point fixture.
constexpr double nan_value = std::numeric_limits<double>::quiet_NaN();
/// Extreme count used to exercise integer range checks.
constexpr auto huge = std::numeric_limits<std::uint64_t>::max();

static_assert(noexcept(disk(unit, 0, 1)));
static_assert(noexcept(clopper_pearson({1, 0}, 0.95)));
static_assert(noexcept(zero_hit_trials(1e-4, 0.95)));

/**
 * @brief Check both one-sided endpoints against independent binomial inversions.
 * @param counts Number of trials and hits.
 * @param confidence Marginal one-sided confidence.
 * @param lower Expected lower limit.
 * @param upper Expected upper limit.
 */
void endpoints(Counts counts, double confidence, double lower, double upper) {
    const auto result = clopper_pearson(counts, confidence);
    CHECK(result && result->confidence == confidence);
    CHECK(result && std::abs(result->lower - lower) <= 2e-13 * lower);
    CHECK(result && std::abs(result->upper - upper) <= 2e-13 * upper);
}

/** @brief Check small and rare counts using 65-digit direct binomial sums. */
void binomial() {
    endpoints({1, 0}, .95, 0., .95);
    endpoints({1, 1}, .95, .05, 1.);
    endpoints({20, 4}, .95, .0713538843086181846, .401028117331974645);
    endpoints({10, 5}, .95, .222441101008129079, .777558898991870921);
    endpoints({100, 1}, .9, .00105305030954561830, .038339497495386964);
    endpoints({100, 5}, .99, .0129689213270232541, .125851730697678639);
    endpoints({10, 9}, .01, .984461861282304503, .630957344480193249);
    endpoints({1'000'000'000, 1}, .95, 5.12932943862350324e-11, 4.74386450951038536e-9);
    endpoints({20'000'000'000, 1}, .95, 2.56466471937424026e-12, 2.37193225897328382e-10);

    // Direct sums starting at P(X=0), evaluated at 85 decimal digits. Both
    // adjacent values on the inside of each returned interval overspend
    // the selected tail probability. Exercise both directions of rounding.
    const auto exact_bracket = [](Counts counts, double lower, double upper) {
        const auto report = fixed(counts, .9999, .1);
        CHECK(report && report->central.lower == lower);
        CHECK(report && report->central.upper == upper);
    };
    exact_bracket({436162, 1998}, 0x1.12d6e1dccdcb0p-8, 0x1.47246e192fa3dp-8);
    exact_bracket({3272653, 2008}, 0x1.2684411ec8e65p-11, 0x1.5e884a462d2fbp-11);
    exact_bracket({13196630, 2022}, 0x1.2645f8fb7d5e9p-13, 0x1.5e0b7014c480ap-13);
    exact_bracket({4136504654ULL, 1982}, 0x1.d6bd2b8d6dac1p-22, 0x1.187888617a54bp-21);

    // For these reversed marginal intervals, an exact integer binomial sum
    // gives P(X > hits) >= 2^-1022 at U and a smaller tail at its predecessor.
    const auto tiny = std::numeric_limits<double>::min();
    const auto two = clopper_pearson({12, 1}, tiny);
    const auto three = clopper_pearson({2500, 2}, tiny);
    CHECK(two && two->upper == 0x1.f82ec882c0f9bp-515);
    CHECK(three && three->upper == 0x1.e051f27cb35c2p-352);

    // For n=4 the upper tail is 4p^3 - 3p^4. For n=3 it is 3p^2 - 2p^3.
    // At the power of two just below each expected limit the leading term
    // equals the target. The negative correction proves the strict inequality.
    const auto cubic = clopper_pearson({4, 2}, 0x1p-1021);
    const auto shifted = clopper_pearson({4, 2}, 0x1p-1018);
    const auto quadratic = clopper_pearson({3, 1}, 0x1.8p-1021);
    CHECK(cubic && cubic->upper == 0x1.0000000000001p-341);
    CHECK(shifted && shifted->upper == 0x1.0000000000001p-340);
    CHECK(quadratic && quadratic->upper == 0x1.0000000000001p-511);

    // For p=1/2 and n=10, exactly 11 out of 1024 equally likely sequences
    // fall outside each 95% one-sided limit (0 or 1 hits, 9 or 10 hits).
    unsigned multiplicity = 1, missed_lower = 0, missed_upper = 0;
    for (unsigned h = 0; h <= 10; ++h) {
        const auto r = clopper_pearson({10, h}, .95);
        CHECK(r);
        if (r && r->lower > .5) missed_lower += multiplicity;
        if (r && r->upper < .5) missed_upper += multiplicity;
        multiplicity = multiplicity * (10 - h) / (h + 1);
    }
    CHECK(missed_lower == 11 && missed_upper == 11);

    for (std::uint64_t hits = 0; hits <= 40; ++hits) {
        const auto a = clopper_pearson({40, hits}, .975);
        const auto b = clopper_pearson({40, 40 - hits}, .975);
        CHECK(a && b && std::abs(a->lower + b->upper - 1.) < 2e-15);
        CHECK(a && b && std::abs(a->upper + b->lower - 1.) < 2e-15);
    }
}

/**
 * @brief Require outward binary64 limits at either boundary of the observed hit count.
 *
 * An independent 130-digit calculation of (1-c)^(1/n) and its complement used
 * the exact binary64 confidence c. Round the all-hit limit down and zero-hit
 * limit up. The pilot, its neighbors and the strict 1e-7 boundary are included.
 * @param n Fixed number of trials.
 * @param confidence One-sided confidence as supplied to the driver.
 * @param lower Expected lower endpoint for n hits.
 * @param upper Expected upper endpoint for zero hits.
 */
void boundary_limits(std::uint64_t n, double confidence, double lower, double upper) {
    const auto none = clopper_pearson({n, 0}, confidence);
    const auto all = clopper_pearson({n, n}, confidence);
    CHECK(none && none->upper == upper && none->lower == 0.);
    CHECK(all && all->lower == lower && all->upper == 1.);
}

/** @brief Verify sample-size minimality, including the equality convention. */
void zero_hits() {
    constexpr auto central = (1. + .9999) * .5;
    boundary_limits(1, central, 0x1.a36e2eb1c4000p-15, central);
    boundary_limits(2, central, 0x1.cf68d4fff031bp-8, 0x1.fc612e56001fap-1);
    boundary_limits(8192, central, 0x1.ff61a3d32ae72p-1, 0x1.3cb859aa31b94p-10);
    boundary_limits(8193, central, 0x1.ff61a8c520c43p-1, 0x1.3cae75be77959p-10);
    boundary_limits(8194, central, 0x1.ff61adb6c7931p-1, 0x1.3ca49270d9d08p-10);
    boundary_limits(8193, .25, 0x1.fffb65d198ec4p-1, 0x1.268b99c4ef20cp-15);
    boundary_limits(29'957'321, .95, 0x1.fffffca501ac3p-1, 0x1.ad7f29e4f6217p-24);
    boundary_limits(29'957'322, .95, 0x1.fffffca501ae1p-1, 0x1.ad7f28f46d632p-24);
    boundary_limits(2, .75, .5, .5);
    // For n=2, 2p-p^2 is strictly below the target at p=2^-1023.
    boundary_limits(2, 0x1p-1022, 0x1.fffffffffffffp-1, 0x0.8000000000001p-1022);
    for (auto n : {1ULL, 29'957'321ULL, 29'957'322ULL}) {
        const auto study = fixed({n, 0}, .95, .1);
        const auto analytic = -std::expm1(std::log(.05) / static_cast<double>(n));
        CHECK(study && study->precision == Precision::inadequate && study->fraction == 0.);
        CHECK(study && std::abs(study->marginal.upper / analytic - 1.) < 1.e-14);
        CHECK(study && (study->marginal.upper < 1e-7) == (n == 29'957'322ULL));
    }
    CHECK(fixed({10000, 1000}, .95, .1)->precision == Precision::met);
    CHECK(fixed({10000, 1}, .95, .1)->precision == Precision::inadequate);
    CHECK(fixed({10000, 10000}, .95, .1)->precision == Precision::met);
    CHECK(fixed({10000, 1000}, .95, {})->precision == Precision::unspecified);
    CHECK(!fixed({0, 0}, .95, .1) && !fixed({10, 11}, .95, .1));
    CHECK(!fixed({10, 10}, .95, 0.) && !fixed({10, 1}, 1., .1));
    const auto one = zero_hit_trials(.5, .5);
    CHECK(one && *one == 1);
    for (const auto& [target, expected] :
         std::array{std::pair{1e-4, 29'956ULL}, std::pair{1e-6, 2'995'731ULL},
                    std::pair{1e-7, 29'957'322ULL}, std::pair{1e-8, 299'573'226ULL},
                    std::pair{1e-9, 2'995'732'273ULL}, std::pair{1e-10, 29'957'322'735ULL}}) {
        const auto n = zero_hit_trials(target, .95);
        CHECK(n && *n == expected);
        const auto enough = clopper_pearson({expected, 0}, .95);
        const auto short_run = clopper_pearson({expected - 1, 0}, .95);
        CHECK(enough && enough->lower == 0 && enough->upper > 0 && enough->upper <= target);
        CHECK(short_run && short_run->upper > target);
    }
}

/** @brief Compare deterministic hits and a centered-disk analytic probability. */
void fixed_trials() {
    const auto a = disk(unit, 0, unit.trials);
    const auto b = disk(correlated, 0, correlated.trials);
    CHECK(a && a->hits == 3273);
    CHECK(b && b->hits == 1557);
    const auto middle = disk(correlated, 117, 347);
    CHECK(middle && middle->hits == 78);
    auto large = correlated;
    large.trials = 1'000'001'000;
    const auto offset = disk(large, 1'000'000'000, 1000);
    CHECK(offset && offset->hits == 201);
    large.trials = 20'000'000'000;
    const auto low = disk(large, 0, 8192);
    const auto high = disk(large, 1ULL << 32, 8192);
    CHECK(low && high && low->hits != high->hits);
    const auto interval = clopper_pearson({unit.trials, 3273}, .99);
    const double truth = -std::expm1(-.5);
    CHECK(interval && interval->lower < truth && interval->upper > truth);
    auto remote = unit;
    remote.plane.mean_m = {100., 0.};
    const auto misses = disk(remote, 0, remote.trials);
    CHECK(misses && misses->hits == 0);
    auto wide = unit;
    wide.radius_m = 100.;
    const auto hits = disk(wide, 0, wide.trials);
    CHECK(hits && hits->hits == wide.trials);
}

/** @brief Partition in an arbitrary execution order and reduce in index order. */
void partition() {
    const auto end = disk(correlated, 464, 7728);
    const auto start = disk(correlated, 0, 117);
    const auto middle = disk(correlated, 117, 347);
    CHECK(start && middle && end);
    if (!start || !middle || !end) return;
    std::array shards{*start, *middle, *end};
    const auto result = aggregate(correlated, shards);
    CHECK(result && result->trials == 8192 && result->hits == 1557);
    CHECK(!aggregate(correlated, std::span{shards}.first(2)));
    CHECK(!aggregate(correlated, {}));
    CHECK(!aggregate(unit, shards));
    ++shards[1].study.seed;
    CHECK(!aggregate(correlated, shards));
    shards[1] = *start;
    CHECK(!aggregate(correlated, shards));
    shards[1] = *middle;
    ++shards[1].first;
    CHECK(!aggregate(correlated, shards));
    shards[1] = *middle;
    shards[1].hits = huge;
    CHECK(!aggregate(correlated, shards));
    shards[1].count = huge;
    CHECK(!aggregate(correlated, shards));
}

/** @brief Reject invalid plans before sampling and unsupported confidence requests. */
void invalid() {
    for (double v : {0., -1., nan_value, std::numeric_limits<double>::infinity(), 1.1}) {
        CHECK(!clopper_pearson({10, 1}, v));
        CHECK(!zero_hit_trials(.2, v));
        CHECK(!zero_hit_trials(v, .95));
    }
    const double subnormal = std::numeric_limits<double>::denorm_min();
    CHECK(!clopper_pearson({1000, 1}, subnormal));
    CHECK(!zero_hit_trials(.1, subnormal));
    CHECK(!clopper_pearson({1, 1}, 1));
    CHECK(!clopper_pearson({0, 0}, .95));
    CHECK(!clopper_pearson({2, 3}, .95));
    CHECK(!clopper_pearson({huge, 0}, .95));
    CHECK(!zero_hit_trials(1e-300, .95));
    CHECK(!disk(unit, huge, 1));
    CHECK(!disk(unit, 0, huge));
    CHECK(!disk(unit, 0, 0));
    CHECK(!disk(unit, unit.trials, 1));
    CHECK(!disk(unit, unit.trials - 1, 2));
    auto study = unit;
    study.trials = max_shard_trials + 1;
    CHECK(!disk(study, 0, study.trials));
    study.trials = huge;
    CHECK(!disk(study, 0, 1));
    study = unit;
    study.radius_m = 0;
    CHECK(!disk(study, 0, 1));
    study.radius_m = nan_value;
    CHECK(!disk(study, 0, 1));
    study = unit;
    study.plane.mean_m[1] = nan_value;
    CHECK(!disk(study, 0, 1));
    for (double xy : {1., -1., 1.1, nan_value}) {
        study = unit;
        study.plane.xy_m2 = xy;
        CHECK(!disk(study, 0, 1));
    }
    study = unit;
    study.plane.xx_m2 = 1e-15;
    CHECK(!disk(study, 0, 1));
}
} // namespace

/**
 * @brief Run the study sampling tests.
 * @return Nonzero when any check fails.
 */
int main() {
    static_assert(error_name(Error::invalid_input) == "invalid_input" &&
                  error_name(Error::mixed_study) == "mixed_study" &&
                  error_name(Error::incomplete) == "incomplete");
    binomial();
    zero_hits();
    fixed_trials();
    partition();
    invalid();
    return finish();
}
