/**
 * @file test_contracts.cpp
 * @brief Test measurement validation and reporting input failures.
 * @author Watson
 */
#include "check.hpp"
#include <conjkit/reporting/near_earth.hpp>

#include <limits>
#include <type_traits>

using namespace conjkit;
using reporting::replay;

namespace {
/**
 * @brief Verify that an operation failed for the specified reason.
 * @tparam T Type the operation would have returned on success.
 * @param result Checked operation result.
 * @param fault Expected validation or arithmetic fault.
 */
template <class T> void expect_fault(Result<T> result, Fault fault) {
    CHECK(!result && result.error() == fault);
}

/**
 * @brief Check endpoint rejection and valid boundary values in all numeric representations.
 * @tparam Quantity Measurement type under test.
 * @param fault Expected rejection code for invalid values of this type.
 */
template <class Quantity> void invalid_numbers(Fault fault) {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double inf = std::numeric_limits<double>::infinity();
    for (double x : {-1., -inf, inf, nan}) {
        expect_fault(Quantity::binary64(x), fault);
        expect_fault(Quantity::enclosure(x, 1.), fault);
        expect_fault(Quantity::enclosure(0., x), fault);
    }
    expect_fault(Quantity::decimal(-1, -8), fault);
    expect_fault(Quantity::enclosure(1., 0.), fault);
    CHECK(Quantity::binary64(0.));
    CHECK(Quantity::enclosure(0., 1.));
    CHECK(Quantity::decimal(0, 25));
}
} // namespace

/**
 * @brief Run domain, identity, profile and duration-overflow checks.
 * @return Zero for a complete pass and one if any contract check failed.
 */
int main() {
    static_assert(!std::is_default_constructible_v<Probability>);
    static_assert(!std::is_convertible_v<MissMeters, Probability>);
    static_assert(std::is_trivially_copyable_v<ProviderEvent>);
    static_assert(!std::is_reference_v<decltype(Probability::decimal(1, -7)->evidence())>);
    invalid_numbers<Probability>(Fault::bad_probability);
    invalid_numbers<MissMeters>(Fault::bad_distance);
    expect_fault(Probability::decimal(100000000000000001LL, -17), Fault::bad_probability);
    expect_fault(Probability::decimal(1, std::numeric_limits<int>::max()), Fault::bad_probability);
    expect_fault(Probability::binary64(1.01), Fault::bad_probability);
    expect_fault(Probability::enclosure(0., 1.01), Fault::bad_probability);
    CHECK(Probability::decimal(1000, -3));
    CHECK(Probability::decimal(1, std::numeric_limits<int>::min()));
    CHECK(MissMeters::binary64(std::numeric_limits<double>::max()));

    expect_fault(TcaWindow::between(Instant{5}, Instant{4}), Fault::bad_time);
    const auto p = ReportingProfile::near_earth_v17(Service::basic, Source::hac);
    CHECK(p.digest() == near_earth_v17::sha256);
    CHECK(ReportingProfile{}.digest().empty());
    ProviderEvent e{};
    expect_fault(replay(e, p), Fault::bad_identity);
    e.observation.primary = 5;
    e.observation.secondary = 5;
    e.observation.message_id = 1;
    expect_fault(replay(e, p), Fault::bad_identity);
    e.observation.secondary = 6;
    CHECK(replay(e, p));
    expect_fault(replay(e, {}), Fault::unsupported_profile);
    auto bad = p;
    bad.revision = static_cast<Revision>(255);
    expect_fault(replay(e, bad), Fault::unsupported_profile);
    bad = p;
    bad.service = static_cast<Service>(255);
    expect_fault(replay(e, bad), Fault::unsupported_profile);
    bad = p;
    bad.source = static_cast<Source>(255);
    expect_fault(replay(e, bad), Fault::unsupported_profile);
    e.screen = ScreenEvidence{p, static_cast<Match>(255)};
    expect_fault(replay(e, p), Fault::bad_eligibility);
    e.screen = ScreenEvidence{p, Match::yes};
    expect_fault(
        replay(e, ReportingProfile::near_earth_v17(Service::advanced, Source::owner_ephemeris)),
        Fault::profile_mismatch);

    constexpr Instant first{std::numeric_limits<std::int64_t>::min()};
    constexpr Instant last{std::numeric_limits<std::int64_t>::max()};
    e.screened_at = first;
    e.tca = TcaWindow::point(last);
    expect_fault(replay(e, p), Fault::time_overflow);
    e.screened_at = last;
    e.tca = TcaWindow::point(first);
    expect_fault(replay(e, p), Fault::time_overflow);
    e.screened_at = Instant{0};
    auto r = replay(e, p);
    CHECK(r && r->time == TimeState::past);
    e.tca = TcaWindow::point(last);
    r = replay(e, p);
    CHECK(r && r->routine.match == Match::no);
    return finish();
}
