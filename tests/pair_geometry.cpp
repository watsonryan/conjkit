/**
 * @file pair_geometry.cpp
 * @brief Check nominal relative motion, minimum separation and coverage gaps on analytic paths.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/pair_geometry.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string_view>
#include <vector>

namespace {
using namespace conjkit;
using namespace std::chrono_literals;
namespace ps = pair_screen;
namespace tr = trajectory;

/// @brief Offset the sample times to expose loss of nanoseconds in absolute binary64 timestamps.
/// @param seconds Elapsed whole seconds.
/// @return TAI epoch on the fixture's time grid.
constexpr Instant at(int seconds) {
    return {1'800'000'000'034'567'890LL + 1'000'000'000LL * seconds};
}

/// @brief Build tracks with relative position (30, 0, 100 (t - 5)) in meters.
/// @param spacing Largest accepted spacing between original samples.
/// @param both Include the secondary as well as the primary.
/// @return Normalized tracks with unequal source grids.
tr::Ledger tracks(std::chrono::seconds spacing = 10s, bool both = true) {
    tr::NativeProduct a, b;
    a.object_id = "A";
    b.object_id = "B";
    for (auto* body : {&a, &b}) {
        const bool second = body == &b;
        auto& arc = body->segments.emplace_back();
        arc.frame = ReferenceFrame::gcrf;
        arc.profile = tr::Profile::cubic;
        for (int t : second ? std::vector{0, 3, 7, 10} : std::vector{0, 4, 10}) {
            const Vec3 p{7.e6 + (second ? 30. : 0.), 7500. * t, second ? 100. * (t - 5) : 0.};
            arc.samples.push_back({at(t), {p, {0., 7500., second ? 100. : 0.}}});
        }
    }
    const auto bounds = digest::sha256("exact straight tracks");
    const std::array pair{tr::NativeSource{a, 1, 1, {}, MotionBounds{0., 0.}, bounds},
                          tr::NativeSource{b, 2, 1, {}, MotionBounds{0., 0.}, bounds}};
    return tr::normalize(std::span{pair}.first(both ? 2 : 1),
                         {at(0), at(10), ReferenceFrame::gcrf, spacing})
        .value();
}

/// @brief Compare the reported minimum with the analytic closest approach.
void minimum() {
    const auto ledger = tracks();
    const auto survey = ps::survey(ledger);
    CHECK(survey.gaps.empty() && survey.available + 1 == ledger.edges().size());
    CHECK(survey.minimum && survey.minimum->tca == at(5));
    if (!survey.minimum) return;
    const auto& m = *survey.minimum;
    CHECK(std::abs(m.miss_m - 30.) < 1e-9 && std::abs(m.speed_mps - 100.) < 1e-9);
    CHECK(std::abs(m.position_m[0] - 30.) < 1e-9 && std::abs(m.position_m[2]) < 1e-6 &&
          std::abs(m.velocity_mps[2] - 100.) < 1e-9);
    // The primary moves along Y at X = 7000 km, so the radial axis is close to X.
    CHECK(m.rtn_m &&
          std::abs(std::hypot((*m.rtn_m)[0], (*m.rtn_m)[1], (*m.rtn_m)[2]) - m.miss_m) < 1e-9 &&
          (*m.rtn_m)[0] > 29.99);
}

/// @brief Keep an interval without usable samples out of the search and report its reason.
void gaps() {
    // The primary samples at 4 s and 10 s are farther apart than the five-second limit.
    const auto survey = ps::survey(tracks(5s));
    CHECK(!survey.gaps.empty() && survey.gaps.front().begin == at(4) &&
          survey.gaps.back().end == at(10) &&
          survey.gaps.front().reason == pair_screen::Reason::spacing_limit);
    CHECK(survey.minimum && survey.minimum->tca == at(4) &&
          std::abs(survey.minimum->miss_m - std::hypot(30., 100.)) < 1e-9);

    const auto single = tracks(10s, false);
    const auto alone = ps::survey(single);
    CHECK(!alone.minimum && alone.gaps.empty() && alone.available + 1 == single.edges().size());
}

/// @brief Evaluate both original stencils at one instant inside a shared interval.
void relative() {
    const auto ledger = tracks();
    const auto grid = ledger.edges();
    const auto bodies = ledger.tracks();
    std::size_t i{};
    while (i + 2 < grid.size() && at(6) >= grid[i + 1])
        ++i;
    const auto point = ps::relative(bodies[0].arcs[i], bodies[1].arcs[i], at(6));
    CHECK(point && std::abs(point->position_m[0] - 30.) < 1e-9 &&
          std::abs(point->position_m[2] - 100.) < 1e-9 &&
          std::abs(point->velocity_mps[2] - 100.) < 1e-9 && point->rtn_m);
}

/// @brief Name interval statuses and subtract instants across the time origin.
void helpers() {
    CHECK(tr::status_reason(tr::Status::available).empty());
    CHECK(tr::status_reason(tr::Status::gap) == "gap" &&
          tr::status_reason(tr::Status::spacing_limit) == "spacing_limit" &&
          tr::status_reason(tr::Status::arithmetic_range) == "arithmetic_range");
    constexpr auto lowest = std::numeric_limits<std::int64_t>::min();
    constexpr auto highest = std::numeric_limits<std::int64_t>::max();
    static_assert(ns_between(Instant{-5}, Instant{7}) == 12);
    static_assert(ns_between(Instant{lowest}, Instant{highest}) ==
                  std::numeric_limits<std::uint64_t>::max());
    static_assert(delta_ns(Instant{7}, Instant{-5}) == -12. &&
                  delta_ns(Instant{-5}, Instant{7}) == 12.);
    CHECK(delta_ns(at(0), at(10)) == 1.e10);
}
} // namespace

/// @brief Require one distinct published name per reason and an exact inverse lookup.
void reason_names() {
    using ps::Reason;
    static_assert(ps::reason_name(Reason::none).empty());
    static_assert(ps::reason_name(Reason::gap) == "gap");
    static_assert(ps::reason_name(Reason::missing_dependence) == "missing_dependence");
    static_assert(ps::reason_name(Reason::covariance) == "covariance");
    static_assert(ps::find_reason("") == Reason::none);
    static_assert(ps::find_reason("slow_encounter") == Reason::slow_encounter);
    static_assert(!ps::find_reason("Gap") && !ps::find_reason("gap ") &&
                  !ps::find_reason("unknown"));
    std::vector<std::string_view> names;
    for (int value = 0; value < 256; ++value) {
        const auto reason = static_cast<Reason>(value);
        const auto name = ps::reason_name(reason);
        if (name == "unknown") continue;
        // Every name is lowercase words joined by underscores, and reads back as its value.
        CHECK(name.find_first_not_of("abcdefghijklmnopqrstuvwxyz_") == std::string_view::npos);
        CHECK(ps::find_reason(name) == reason);
        CHECK(std::ranges::find(names, name) == names.end());
        names.push_back(name);
    }
    CHECK(names.size() == 53 && names.front().empty());
    CHECK(ps::reason_name(static_cast<Reason>(250)) == "unknown");
}

/// @brief Run the nominal geometry checks.
/// @return Nonzero on any failure.
int main() {
    minimum();
    gaps();
    relative();
    helpers();
    reason_names();
    return finish();
}
