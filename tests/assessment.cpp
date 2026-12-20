/**
 * @file assessment.cpp
 * @brief Verify that local review priority preserves uncertainty and external alerts.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/assessment.hpp>
#include <cmath>
#include <limits>

using namespace conjkit;
using namespace conjkit::assessment;

namespace {
/// @brief Verify independent local binary policies and the precedence of delivered alerts.
void planning_boundaries() {
    using enum Match;
    using enum Priority;
    const Instant now{10};
    Evidence e{.miss = *MissMeters::enclosure(100, 120),
               .radius = *MissMeters::enclosure(1, 10),
               .coverage_complete = true,
               .valid_until = Instant{15},
               .review_by = Instant{20}};
    for (const double cut : {1e-8, 1e-7, 1e-6, 1e-4, .02731}) {
        const auto lo = std::nextafter(cut, 0.);
        const auto hi = std::nextafter(cut, 1.);
        auto check_policy = [&](Probability pc, Match expected, Priority priority, bool high) {
            e.pc = pc;
            e.observed_emergency = false;
            const auto local = evaluate(e, Policy{cut}, now);
            CHECK(local && local->priority == priority && local->probability == expected &&
                  local->high_estimate == high && !local->observed_emergency);
            e.observed_emergency = true;
            const auto delivered = evaluate(e, Policy{cut}, now);
            CHECK(delivered && delivered->observed_emergency && delivered->priority == plan &&
                  delivered->probability == expected && delivered->high_estimate == high);
        };
        check_policy(*Probability::binary64(lo), unknown, review, false);
        check_policy(*Probability::binary64(cut), unknown, plan, true);
        check_policy(*Probability::binary64(hi), unknown, plan, true);
        check_policy(*Probability::enclosure(lo, lo), no, monitor, false);
        check_policy(*Probability::enclosure(lo, cut), unknown, review, false);
        check_policy(*Probability::enclosure(lo, hi), unknown, review, false);
        check_policy(*Probability::enclosure(cut, cut), yes, plan, false);
        check_policy(*Probability::enclosure(cut, hi), yes, plan, false);
        check_policy(*Probability::enclosure(hi, hi), yes, plan, false);
    }
}
} // namespace

/// @brief Exercise equality, overlapping bounds, stale evidence and independent escalation.
/// @return Zero on success, nonzero for invalid input or a failed check.
int main() {
    planning_boundaries();
    const Policy policy{1e-4};
    const Instant now{10};
    Evidence e{.pc = *Probability::enclosure(0, 1e-6),
               .miss = *MissMeters::enclosure(100, 120),
               .radius = *MissMeters::enclosure(1, 10),
               .coverage_complete = true,
               .valid_until = Instant{15},
               .review_by = Instant{20}};
    auto r = evaluate(e, policy, now);
    CHECK(r && r->priority == Priority::monitor && r->probability == Match::no &&
          r->overlap == Match::no);
    e.observed_emergency = true;
    CHECK(evaluate(e, policy, now)->priority == Priority::plan);
    e.observed_emergency = false;
    e.pc = *Probability::enclosure(1e-4, 1e-4);
    CHECK(evaluate(e, policy, now)->probability == Match::yes);
    e.pc = *Probability::enclosure(0., 1e-4);
    CHECK(evaluate(e, policy, now)->probability == Match::unknown);
    CHECK(evaluate(e, policy, now)->priority == Priority::review);
    e.pc = *Probability::binary64(0);
    CHECK(evaluate(e, policy, now)->priority == Priority::review);
    e.pc = *Probability::binary64(2e-4);
    r = evaluate(e, policy, now);
    CHECK(r && r->priority == Priority::plan && r->probability == Match::unknown &&
          r->high_estimate);
    e.pc = *Probability::decimal(1, -8);
    CHECK(evaluate(e, policy, now)->priority == Priority::review);
    e.pc = *Probability::decimal(1, -4);
    r = evaluate(e, policy, now);
    CHECK(r && r->priority == Priority::plan && r->high_estimate &&
          r->probability == Match::unknown);
    e.pc = *Probability::decimal(1, 0);
    CHECK(evaluate(e, {1.}, now)->priority == Priority::plan);
    e.pc = *Probability::decimal(9999999999999998, -20);
    CHECK(evaluate(e, policy, now)->priority == Priority::review);
    e.pc = *Probability::decimal(1, std::numeric_limits<int>::min());
    CHECK(evaluate(e, policy, now)->priority == Priority::review);
    e.pc = *Probability::decimal(0, std::numeric_limits<int>::max());
    CHECK(evaluate(e, policy, now)->priority == Priority::review);
    e.pc.reset();
    e.miss = *MissMeters::enclosure(10, 20);
    r = evaluate(e, policy, now);
    CHECK(r && r->priority == Priority::plan && r->overlap == Match::unknown);
    e.miss = *MissMeters::enclosure(0, 1);
    CHECK(evaluate(e, policy, now)->overlap == Match::yes);
    e.miss.reset();
    CHECK(evaluate(e, policy, now)->priority == Priority::review);
    e.pc = *Probability::enclosure(0, 1e-6);
    e.miss = *MissMeters::enclosure(100, 110);
    e.coverage_complete = false;
    CHECK(evaluate(e, policy, now)->priority == Priority::review);
    e.coverage_complete = true;
    CHECK(evaluate(e, policy, {15})->priority == Priority::review);
    CHECK(evaluate(e, policy, {20})->priority == Priority::plan);
    e.review_by.reset();
    CHECK(evaluate(e, policy, now)->priority == Priority::review);
    e.radius = *MissMeters::enclosure(0, 0);
    CHECK(!evaluate(e, policy, now));
    CHECK(!evaluate({}, Policy{0}, now));
    CHECK(!evaluate({}, Policy{std::numeric_limits<double>::quiet_NaN()}, now));
    using namespace std::chrono_literals;
    const Margins margins{1ns, 2ns, 3ns, 4ns, 5ns, 6ns};
    const auto due = review_deadline({31}, margins);
    CHECK(due && *due == now);
    CHECK(review_deadline({0}, margins)->tai_ns == -21);
    CHECK(review_deadline({0}, Margins{})->tai_ns == 0);
    e.review_by = *due;
    e.radius = *MissMeters::enclosure(1, 10);
    CHECK(evaluate(e, policy, {9})->priority == Priority::monitor);
    CHECK(evaluate(e, policy, now)->priority == Priority::plan);
    auto negative = margins;
    negative.trade = -1ns;
    CHECK(review_deadline({31}, negative).error() == Error::invalid_margin);
    constexpr auto minimum = std::numeric_limits<std::int64_t>::min();
    CHECK(review_deadline({minimum + 21}, margins)->tai_ns == minimum);
    CHECK(review_deadline({minimum + 20}, margins).error() == Error::time_overflow);
    constexpr auto maximum = std::numeric_limits<std::int64_t>::max();
    const auto longest = std::chrono::nanoseconds::max();
    CHECK(review_deadline({maximum}, {longest, longest, 1ns, 0ns, 0ns, 0ns})->tai_ns == minimum);
    CHECK(review_deadline({maximum}, {longest, longest, 2ns, 0ns, 0ns, 0ns}).error() ==
          Error::time_overflow);
    return finish();
}
