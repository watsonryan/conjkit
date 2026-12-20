/**
 * @file test_bounded.cpp
 * @brief Inject clock, identity, budget and output faults into the bounded replay path.
 * @author Watson
 */
#include "check.hpp"
#include <conjkit/reporting/bounded.hpp>
#include <cstdio>
#include <cfenv>
#include <limits>

using namespace conjkit;
using namespace conjkit::reporting;
namespace {
/// @brief Simulated monotonic clock with a controlled reversal.
struct Timer {
    std::uint64_t tick{}; ///< Next simulated tick.
    bool backward{};      ///< Reverse after the first tick.
};
/// @brief Supply one deterministic test tick.
/// @param state Non-null timer object.
/// @return Next tick on the injected clock.
std::uint64_t read_tick(void* state) noexcept {
    auto& t = *static_cast<Timer*>(state);
    if (t.backward && t.tick > 1) return 0;
    return t.tick++;
}
} // namespace
/// @brief Compare each output against direct replay and mark partial work for review.
/// @return Failure count converted to process status.
int main() {
    // Check the actual floating-point environment used by this replay driver.
    volatile double normal = std::numeric_limits<double>::min();
    volatile double smallest = std::numeric_limits<double>::denorm_min();
    volatile double unit = 1.;
    volatile double epsilon = std::numeric_limits<double>::epsilon();
    CHECK(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
    CHECK(std::fegetround() == FE_TONEAREST);
    CHECK(normal * .5 > 0 && smallest + smallest > smallest);
    CHECK(unit + epsilon * .5 == unit && unit + epsilon * 1.5 == unit + epsilon * 2.);
    Timer timer{};
    std::array<Job, 70> input{};
    std::array<Row, 70> output{};
    for (unsigned i = 0; i < input.size(); ++i) {
        auto& item = input[i];
        item.profile = profiles[i % profiles.size()];
        item.event.observation = {1, 2, 100 + i, 1, {}, {}, true, i % 7 == 0, false};
        item.event.screened_at = Instant{0};
        item.event.tca = TcaWindow::point({10});
        item.event.screen = ScreenEvidence{item.profile, Match::yes};
        item.event.pc = *Probability::decimal(1, i % 3 == 0 ? -4 : -8);
        item.event.miss = *MissMeters::decimal(1000, 0);
    }
    input[7].event.observation.primary = 2;
    input[16].profile = {};
    input[26].event.tca.reset();
    input[44].event.screen.reset();
    Slice slice{11, 0};
    const Budget budget{64, 1000, &timer, read_tick};
    auto first = cycle(input, 11, slice, output, budget);
    CHECK(first.stop == Stop::quantum && first.used == 64 && first.next.offset == 64 &&
          first.review);
    auto last = cycle(input, 11, first.next, std::span{output}.subspan(64), budget);
    CHECK(last.stop == Stop::done && last.used == 6 && last.next.offset == 70);
    CHECK(first.faults == 2);
    for (std::size_t i = 0; i < input.size(); ++i) {
        const auto& row = output[i];
        const auto expected = replay(input[i].event, input[i].profile);
        CHECK(row.index == i && row.observation.message_id == 100 + i &&
              row.observation.can_received == (i % 7 == 0));
        CHECK(row.decision.has_value() == expected.has_value());
        if (expected && row.decision) {
            CHECK(row.decision->routine.match == expected->routine.match &&
                  row.decision->emergency.match == expected->emergency.match);
        } else if (!expected && !row.decision)
            CHECK(row.decision.error() == expected.error() && row.review);
        CHECK(!row.observation.can_received || row.review);
        const auto trace = wire(row);
        for (auto byte : trace)
            std::printf("%02x", static_cast<unsigned>(byte));
        std::printf("\n");
    }
    CHECK(output[26].review && output[44].review);
    CHECK(cycle(input, 12, slice, output, budget).stop == Stop::snapshot);
    CHECK(cycle(input, 11, {11, 71}, output, budget).stop == Stop::cursor);
    CHECK(cycle(input, 11, slice, {}, budget).stop == Stop::capacity);
    CHECK(cycle(input, 11, slice, output, {65, 1000, &timer, read_tick}).stop == Stop::budget);
    CHECK(cycle(input, 11, slice, output, {1, 1000, nullptr, nullptr}).stop == Stop::budget);
    timer = {0, false};
    auto partial = cycle(input, 11, slice, output, {10, 3, &timer, read_tick});
    CHECK(partial.review && partial.used == 1 && partial.next.offset == 1 &&
          partial.stop == Stop::deadline);
    timer = {1, true};
    CHECK(cycle(input, 11, slice, output, budget).stop == Stop::clock);
    timer = {};
    auto short_page = cycle(input, 11, slice, std::span{output}.first(1), budget);
    CHECK(short_page.stop == Stop::capacity && short_page.used == 1 && short_page.next.offset == 1);
    auto partial_input = input[0];
    partial_input.event.observation = {1, 2, 1, 1, {}, {}, false, false, false};
    partial_input.event.tca = TcaWindow::point({4LL * 86400 * 1000000000});
    partial_input.event.pc.reset();
    const auto unknown = cycle(std::array{partial_input}, 11, slice, output, budget);
    CHECK(unknown.review && output.front().review);
    CHECK(output.front().decision && output.front().decision->routine.match == Match::no &&
          has_reason(output.front().decision->routine.unresolved, Reason::pc));
    partial_input.event.pc = *Probability::decimal(1, -9);
    const auto negative = cycle(std::array{partial_input}, 11, slice, output, budget);
    CHECK(!negative.review && !output.front().review);
    return finish();
}
