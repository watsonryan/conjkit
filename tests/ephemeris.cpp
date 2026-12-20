/**
 * @file ephemeris.cpp
 * @brief Verify OEM coverage, interpolation profiles, usable windows and control points.
 * @author Watson
 */
#include <conjkit/io/trajectory.hpp>
#include <conjkit/ephemeris.hpp>
#include "reporting/check.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::ephemeris;
using namespace std::chrono_literals;

/// @brief Metadata shared by the synthetic OEM 2.0 examples.
constexpr std::string_view header = R"(CCSDS_OEM_VERS = 2.0
CREATION_DATE = 2020-01-01T00:00:00
ORIGINATOR = TEST
)";

/// @brief Linear primary in kilometers, with a one kilometer per second Y velocity.
constexpr std::string_view straight = R"(META_START
OBJECT_NAME = PRIMARY
OBJECT_ID = 2001-001A
CENTER_NAME = EARTH
REF_FRAME = EME2000
TIME_SYSTEM = UTC
START_TIME = 2020-01-01T00:00:00
STOP_TIME = 2020-01-01T00:00:06
META_STOP
2020-01-01T00:00:00 7000 0 0 0 1 0
2020-01-01T00:00:06 7000 6 0 0 1 0
)";

/// @brief Quadratic separation x(t) = (t-1)(t-5) meters with two encounters.
constexpr std::string_view parabola = R"(META_START
OBJECT_NAME = SECONDARY
OBJECT_ID = 2001-001B
CENTER_NAME = EARTH
REF_FRAME = EME2000
TIME_SYSTEM = UTC
START_TIME = 2020-01-01T00:00:00
STOP_TIME = 2020-01-01T00:00:06
META_STOP
2020-01-01T00:00:00 7000.005 0 0 -0.006 1 0
2020-01-01T00:00:06 7000.005 6 0 0.006 1 0
)";

/// @brief Two discrete primary blocks with no trajectory from 2 through 4 seconds.
constexpr std::string_view broken = R"(META_START
OBJECT_NAME = PRIMARY
OBJECT_ID = 2001-001A
CENTER_NAME = EARTH
REF_FRAME = EME2000
TIME_SYSTEM = UTC
START_TIME = 2020-01-01T00:00:00
STOP_TIME = 2020-01-01T00:00:02
META_STOP
2020-01-01T00:00:00 7000 0 0 0 1 0
2020-01-01T00:00:02 7000 2 0 0 1 0
META_START
OBJECT_NAME = PRIMARY
OBJECT_ID = 2001-001A
CENTER_NAME = EARTH
REF_FRAME = EME2000
TIME_SYSTEM = UTC
START_TIME = 2020-01-01T00:00:04
STOP_TIME = 2020-01-01T00:00:06
META_STOP
2020-01-01T00:00:04 7000 4 0 0 1 0
2020-01-01T00:00:06 7000 6 0 0 1 0
)";

/// @brief Supplied synthetic offsets in chronological order.
constexpr std::array offsets{37s, 37s};
/// @brief Fixed volume in the common EME2000 frame.
constexpr screen::Sphere sphere{.125};
/// @brief Six-second maximum original knot spacing and 10 microsecond time tolerance.
constexpr Options options{io::Frame::eme2000, 6s, {1e-5}};

/**
 * @brief Parse a synthetic OEM using the public host reader.
 * @param blocks One or more OEM metadata and data blocks.
 * @return Parsed OEM or a test failure.
 */
io::Oem product(std::string_view blocks) {
    auto result = io::parse_oem_kvn(std::string(header) + std::string(blocks));
    CHECK(result);
    return result.value();
}

/**
 * @brief Verify the complete fractional partition of one successful interval.
 * @param row Result for one pair of consecutive merged epochs.
 * @param cells Caller-owned storage.
 * @return Count of distinct contact candidates separated by proved outside cells.
 */
unsigned check_interval(const Interval& row, std::span<const screen::Cell> cells) {
    CHECK(row.status == Status::refined && row.motion && row.refinement && !row.fault);
    if (!row.motion || !row.refinement) return 0;
    unsigned passes = 0;
    bool active = false;
    double last = 0;
    for (const auto& c : cells.subspan(row.first_cell, row.refinement->used)) {
        CHECK(c.begin_fraction == last && c.end_fraction > last);
        last = c.end_fraction;
        const bool candidate = c.occupancy != screen::Occupancy::outside;
        if (!active && candidate) ++passes;
        active = candidate;
    }
    CHECK(last == 1.);
    return passes;
}

/** @brief Retain both passes, including when one product introduces a midpoint. */
void passes() {
    const auto a = product(straight), b = product(parabola);
    std::array<Interval, 4> rows{};
    std::array<screen::Cell, 1024> cells{};
    const auto r = contacts({a, offsets}, {b, offsets}, sphere, options, rows, cells);
    CHECK(r && r->intervals == 1 && r->unavailable == 0 && r->unresolved_cells > 0);
    if (!r || !rows[0].motion) return;
    CHECK(rows[0].motion->duration_s == 6.);
    CHECK(rows[0].end.tai_ns - rows[0].begin.tai_ns == 6'000'000'000);
    CHECK(rows[0].motion->control_m[0][0] == 5.);
    CHECK(rows[0].motion->control_m[1][0] == -7.);
    CHECK(rows[0].motion->control_m[2][0] == -7.);
    CHECK(rows[0].motion->control_m[3][0] == 5.);
    CHECK(check_interval(rows[0], cells) == 2);

    auto text = std::string(straight);
    text.insert(text.rfind("2020-01-01T00:00:06"), "2020-01-01T00:00:03 7000 3 0 0 1 0\n");
    const auto a3 = product(text);
    const std::array three{37s, 37s, 37s};
    const auto split = contacts({a3, three}, {b, offsets}, sphere, options, rows, cells);
    CHECK(split && split->intervals == 2 && !split->unavailable);
    if (!split) return;
    CHECK(check_interval(rows[0], cells) == 1 && check_interval(rows[1], cells) == 1);
    CHECK(rows[0].end == rows[1].begin);
    CHECK(rows[0].motion && rows[1].motion &&
          rows[0].motion->control_m[3] == rows[1].motion->control_m[0]);
    CHECK(rows[0].motion && rows[0].motion->control_m[3][0] == -4.);
    CHECK(rows[0].refinement && rows[1].first_cell == rows[0].refinement->used);
    CHECK(rows[1].refinement && rows[1].first_cell + rows[1].refinement->used == split->cells);
    auto short_limit = options;
    short_limit.max_spacing = 3s;
    const auto sparse = contacts({a3, three}, {b, offsets}, sphere, short_limit, rows, cells);
    CHECK(sparse && sparse->unavailable == 2 && sparse->cells == 0);
    CHECK(rows[0].status == Status::spacing_limit && rows[1].status == Status::spacing_limit);
}

/** @brief Test interpolation from either end and loss of storage after the first interval. */
void unequal_grid() {
    auto text = std::string(straight);
    text.insert(text.rfind("2020-01-01T00:00:06"), "2020-01-01T00:00:01 7000 1 0 0 1 0\n"
                                                   "2020-01-01T00:00:05 7000 5 0 0 1 0\n");
    auto a = product(text), b = product(parabola);
    a.segments[0].frame = b.segments[0].frame = io::Frame::gcrf;
    auto gcrf = options;
    gcrf.frame = io::Frame::gcrf;
    constexpr std::array four{37s, 37s, 37s, 37s};
    std::array<Interval, 3> rows{};
    std::array<screen::Cell, 512> cells{};
    const auto result = contacts({a, four}, {b, offsets}, sphere, gcrf, rows, cells);
    CHECK(result && result->intervals == 3 && !result->unavailable);
    if (!result || !rows[1].motion) return;
    const auto& p = rows[1].motion->control_m;
    CHECK(p[0][0] == 0 && p[3][0] == 0);
    CHECK(std::abs(p[1][0] + 16. / 3.) < 1e-14 && std::abs(p[2][0] + 16. / 3.) < 1e-14);
    CHECK(rows[0].motion && rows[0].motion->control_m[3] == p[0]);
    CHECK(rows[2].motion && rows[2].motion->control_m[0] == p[3]);
    CHECK(check_interval(rows[1], cells) == 2);

    const auto tiny =
        contacts({a, four}, {b, offsets}, sphere, gcrf, rows, std::span{cells}.first(1));
    CHECK(tiny && tiny->intervals == 3 && tiny->cells == 1 && tiny->unavailable == 2);
    CHECK(rows[0].refinement && rows[0].refinement->capacity_limited == 1);
    CHECK(rows[1].fault == screen::RefineError::no_storage && rows[2].fault == rows[1].fault);
    CHECK(!contacts({a, four}, {b, offsets}, sphere, gcrf, std::span{rows}.first(2), cells));

    // The offsets preserve order within each product but conflict across products.
    constexpr std::array wrong{37s, 39s, 37s, 37s};
    b.segments.front().start.since_midnight = 2s;
    b.segments.front().samples.front().epoch.since_midnight = 2s;
    const auto order = contacts({a, wrong}, {b, offsets}, sphere, gcrf, rows, cells);
    CHECK(!order && order.error() == Error::invalid_epoch);
}

/** @brief Preserve internal gaps, unsupported frames and both tails of unequal coverage. */
void gaps() {
    auto a = product(broken);
    const auto b = product(parabola);
    std::array<Interval, 8> rows{};
    std::array<screen::Cell, 1024> cells{};
    constexpr std::array four{37s, 37s, 37s, 37s};
    const auto r = contacts({a, four}, {b, offsets}, sphere, options, rows, cells);
    CHECK(r && r->intervals == 3 && r->unavailable == 1);
    CHECK(check_interval(rows[0], cells) == 1 && check_interval(rows[2], cells) == 1);
    CHECK(rows[1].status == Status::missing_primary && !rows[1].refinement && !rows[1].motion);
    CHECK(rows[0].end == rows[1].begin && rows[1].end == rows[2].begin);
    a.segments[1].frame = io::Frame::itrf2014;
    const auto bad = contacts({b, offsets}, {a, four}, sphere, options, rows, cells);
    CHECK(bad && bad->unavailable == 2 && rows[1].status == Status::missing_secondary);
    CHECK(rows[2].status == Status::unsupported_frame);
    auto other = a;
    other.object_id = "OTHER";
    const auto both = contacts({a, four}, {other, four}, sphere, options, rows, cells);
    CHECK(both && rows[1].status == Status::missing_both);
    auto clipped = a;
    clipped.segments.resize(1);
    clipped.segments.front().samples.front().epoch.since_midnight = 1s;
    clipped.segments.front().start.since_midnight = 1s;
    const auto tails = contacts({clipped, offsets}, {b, offsets}, sphere, options, rows, cells);
    CHECK(tails && tails->intervals == 3 && tails->unavailable == 2);
    CHECK(rows[0].status == Status::missing_primary && rows[2].status == Status::missing_primary);
}

/** @brief Screen a declared line with inconsistent endpoint rates only on its usable span. */
void provider_profiles() {
    auto a = product(straight);
    auto source = std::string(header) + std::string(parabola);
    source.insert(source.find("STOP_TIME"), "USEABLE_START_TIME = 2020-01-01T00:00:01.5\n"
                                            "USEABLE_STOP_TIME = 2020-01-01T00:00:05\n");
    source.insert(source.find("META_STOP"), "INTERPOLATION = LINEAR\nINTERPOLATION_DEGREE = 1\n");
    auto b = io::parse_provider_oem_kvn(source).value();
    auto& segment = b.segments[0];
    // The declared line crosses at t=2 s. Neither reported velocity is its derivative.
    segment.samples[0].state.position_m[0] = 6999996;
    segment.samples[1].state.position_m[0] = 7000008;
    segment.samples[0].state.velocity_m_s[1] = 1030;
    segment.samples[1].state.velocity_m_s[1] = 970;
    std::array<Interval, 8> rows{};
    std::array<screen::Cell, 512> cells{};
    const auto run = [&] {
        return contacts({a, offsets}, {b, offsets}, sphere, options, rows, cells);
    };
    const auto clipped = run();
    CHECK(clipped && clipped->intervals == 3 && clipped->unavailable == 2);
    if (!clipped || clipped->intervals != 3) return;
    CHECK(rows[0].status == Status::outside_usable_window &&
          rows[2].status == Status::outside_usable_window);
    CHECK(!rows[0].motion && !rows[2].motion && !rows[0].refinement && !rows[2].refinement);
    const auto t0 = rows[0].begin.tai_ns;
    CHECK(rows[1].begin.tai_ns - t0 == 1'500'000'000 && rows[1].end.tai_ns - t0 == 5'000'000'000);
    CHECK(rows[1].begin == rows[0].end && rows[2].begin == rows[1].end);
    CHECK(check_interval(rows[1], cells) == 1);
    if (!rows[1].motion || !rows[1].refinement) return;
    const auto& controls = rows[1].motion->control_m;
    CHECK(controls[0][0] == -1 && controls[3][0] == 6);
    CHECK(std::abs(controls[1][0] - 4. / 3.) < 1.e-14);
    CHECK(std::abs(controls[2][0] - 11. / 3.) < 1.e-14);
    for (const auto& p : controls)
        CHECK(std::abs(p[1]) < 1.e-10);
    bool retained = false;
    for (const auto& cell : std::span(cells).first(rows[1].refinement->used))
        if (cell.time_bounds_s.begin_s <= .5 && cell.time_bounds_s.end_s >= .5)
            retained |= cell.occupancy != screen::Occupancy::outside;
    CHECK(retained);
    const auto short_rows =
        contacts({a, offsets}, {b, offsets}, sphere, options, std::span(rows).first(2), cells);
    CHECK(!short_rows && short_rows.error() == Error::no_storage);
    // Coincident and staggered usable endpoints merge across the two sources.
    a.segments[0].usable_start = segment.usable_start;
    a.segments[0].usable_stop = segment.stop;
    a.segments[0].usable_stop->since_midnight = 4s;
    segment.interpolation = "LAGRANGE";
    const auto staggered = run();
    CHECK(staggered && staggered->intervals == 4 && staggered->unavailable == 3);
    CHECK(rows[1].end.tai_ns - t0 == 4'000'000'000 && check_interval(rows[1], cells) == 1);
    segment.degree = 7;
    const auto high = run();
    CHECK(high && high->intervals == high->unavailable && high->cells == 0);
    CHECK(rows[1].status == Status::unsupported_interpolation && !rows[1].motion);
    segment.interpolation = "LINEAR";
    const auto malformed = run();
    CHECK(!malformed && malformed.error() == Error::invalid_product);
    segment.degree.reset();
    CHECK(run() && check_interval(rows[1], cells) == 1);
    segment.usable_stop = segment.usable_start;
    const auto single = run();
    CHECK(single && single->intervals == 3 && single->unavailable == 3);
    segment.usable_stop = segment.start;
    const auto reversed = run();
    CHECK(!reversed && reversed.error() == Error::invalid_product);
}

/** @brief Verify one-sided chord slopes on the two sides of a shared sample. */
void linear_knot() {
    const auto a = product(straight);
    auto b = product(parabola);
    auto& segment = b.segments[0];
    auto middle = segment.samples.front();
    middle.epoch.since_midnight = 3s;
    middle.state = {{6999999, 3000, 0}, {-100, 1300, 0}};
    segment.samples.insert(segment.samples.begin() + 1, middle);
    segment.interpolation = "LINEAR";
    constexpr std::array three{37s, 37s, 37s};
    std::array<Interval, 2> rows{};
    std::array<screen::Cell, 512> cells{};
    const auto result = contacts({a, offsets}, {b, three}, sphere, options, rows, cells);
    CHECK(result && result->intervals == 2 && result->unavailable == 0);
    if (!result || !rows[0].motion || !rows[1].motion) return;
    CHECK(check_interval(rows[0], cells) == 1 && check_interval(rows[1], cells) == 1);
    for (std::size_t i = 0; i < 4; ++i) {
        const double expected = 5. - 2. * static_cast<double>(i);
        CHECK(rows[0].motion->control_m[i][0] == expected);
        CHECK(rows[1].motion->control_m[3 - i][0] == expected);
    }
    // A usable boundary already present in the source contributes no extra knot.
    segment.usable_start = middle.epoch;
    const auto clipped = contacts({a, offsets}, {b, three}, sphere, options, rows, cells);
    CHECK(clipped && clipped->intervals == 2 && clipped->unavailable == 1);
    CHECK(rows[0].status == Status::outside_usable_window && rows[1].status == Status::refined);
}

/** @brief Clip a cubic to two interior endpoints and check ambiguous time conversions. */
void cubic_window() {
    const auto a = product(straight);
    auto b = product(parabola);
    auto& segment = b.segments[0];
    segment.interpolation = "HERMITE";
    segment.degree = 3;
    segment.usable_start = segment.start;
    segment.usable_start->since_midnight = 1s;
    segment.usable_stop = segment.stop;
    segment.usable_stop->since_midnight = 5s;
    std::array<Interval, 3> rows{};
    std::array<screen::Cell, 512> cells{};
    const auto clipped = contacts({a, offsets}, {b, offsets}, sphere, options, rows, cells);
    CHECK(clipped && clipped->intervals == 3 && clipped->unavailable == 2);
    if (!clipped || !rows[1].motion) return;
    CHECK(check_interval(rows[1], cells) == 2);
    const auto& p = rows[1].motion->control_m;
    CHECK(p[0][0] == 0 && p[3][0] == 0);
    CHECK(std::abs(p[1][0] + 16. / 3.) < 1.e-14 && std::abs(p[2][0] + 16. / 3.) < 1.e-14);
    auto limit = options;
    limit.max_spacing = 5s;
    const auto sparse = contacts({a, offsets}, {b, offsets}, sphere, limit, rows, cells);
    CHECK(sparse && sparse->unavailable == 3 && rows[1].status == Status::spacing_limit);
    constexpr std::array transition{36s, 37s};
    const auto ambiguous = contacts({a, transition}, {b, transition}, sphere, options, rows, cells);
    CHECK(!ambiguous && ambiguous.error() == Error::invalid_epoch);
    segment.degree.reset();
    const auto unknown = contacts({a, offsets}, {b, offsets}, sphere, options, rows, cells);
    CHECK(unknown && unknown->unavailable == 3 &&
          rows[1].status == Status::unsupported_interpolation);
    segment.degree = 3;
    segment.interpolation.reset();
    const auto orphan = contacts({a, offsets}, {b, offsets}, sphere, options, rows, cells);
    CHECK(!orphan && orphan.error() == Error::invalid_product);
}

/// @brief Reproduce the ten-second OEM crossing, consistent-rate control and definite miss.
/// @param physical_rates Use measured velocities consistent with the linear positions.
/// @param shift_m Cross-line translation, either zero or twenty meters.
void linear_crossing(bool physical_rates, double shift_m) {
    auto a = product(straight), b = product(parabola);
    for (auto* source : {&a, &b}) {
        auto& block = source->segments[0];
        block.interpolation = "LINEAR";
        block.degree = 1;
        block.stop.since_midnight = 10s;
        block.samples[1].epoch = block.stop;
        block.usable_start = io::Utc{block.start.date, 2s};
        block.usable_stop = io::Utc{block.start.date, 8s};
        block.samples[0].state = {{7e6, 0., 0.}, {0., 7500., 0.}};
        block.samples[1].state = {{7e6, 75000., 0.}, {0., 7500., 0.}};
    }
    auto& rows = b.segments[0].samples;
    rows[0].state = {{6999980., shift_m, 0.}, {-.5, 7510.5, 0.}};
    rows[1].state = {{7000040., 75000. + shift_m, 0.}, {.5, 7489.5, 0.}};
    if (physical_rates)
        for (auto& sample : rows)
            sample.state.velocity_m_s = {6., 7500., 0.};
    const auto& base = a.segments[0];
    const auto start = base.start.to_tai(37s).value(), end = base.stop.to_tai(37s).value();
    const std::array steps{io::Offset{base.start.date, 37s}};
    const io::OffsetTable table{steps, std::chrono::year{2020} / 1 / 2};
    const std::array sources{trajectory::Source{a, 1, 1}, trajectory::Source{b, 2, 12}};
    const auto normalized = trajectory::normalize(sources, table, {start, end, base.frame, 10s});
    CHECK(normalized && normalized->edges().size() == 4);
    if (!normalized || normalized->edges().size() != 4) return;
    std::array<Interval, 3> intervals{};
    std::array<screen::Cell, 512> cells{};
    const screen::Sphere volume{10.};
    const Options opts{base.frame, 10s, {1e-4}};
    for (bool shared : {false, true}) {
        const auto result =
            shared ? contacts(*normalized, volume, opts.refinement, intervals, cells)
                   : contacts({a, offsets}, {b, offsets}, volume, opts, intervals, cells);
        CHECK(result && result->intervals == 3 && result->unavailable == 2 && result->cells > 0);
        if (!result || result->intervals != 3) continue;
        if (shared) CHECK(result->identity == normalized->identity());
        CHECK(intervals[0].status == Status::outside_usable_window && !intervals[0].refinement);
        CHECK(intervals[2].status == Status::outside_usable_window && !intervals[2].refinement);
        const auto& inside = intervals[1];
        CHECK(inside.begin.tai_ns - start.tai_ns == 2'000'000'000 &&
              inside.end.tai_ns - start.tai_ns == 8'000'000'000);
        CHECK(inside.motion && inside.refinement && inside.refinement->used == result->cells);
        if (!inside.motion || !inside.refinement) continue;
        for (unsigned i = 0; i < 4; ++i) {
            const auto& p = inside.motion->control_m[i];
            CHECK(std::abs(p[0] - (-8. + 12. * i)) < 1e-8 && std::abs(p[1] - shift_m) < 1e-8);
        }
        bool found = false;
        for (const auto& c : std::span(cells).first(result->cells)) {
            if (shift_m > 0.) CHECK(c.occupancy == screen::Occupancy::outside);
            if (c.time_bounds_s.begin_s <= 4. / 3. && c.time_bounds_s.end_s >= 4. / 3. &&
                c.occupancy == screen::Occupancy::inside)
                found = true;
        }
        CHECK(found == (shift_m == 0.));
    }
    const auto short_buffer =
        contacts(*normalized, volume, opts.refinement, std::span(intervals).first(2), cells);
    CHECK(short_buffer == std::unexpected(Error::no_storage));
    const auto no_cells = contacts(*normalized, volume, opts.refinement, intervals, {});
    CHECK(no_cells && no_cells->unavailable == 3 &&
          intervals[1].fault == screen::RefineError::no_storage);
}

/// @brief A genuine Hermite path crosses twice even though its endpoint chord is constant.
void shared_profiles() {
    auto a = product(straight), b = product(parabola);
    auto& s = b.segments.front();
    s.interpolation = "HERMITE";
    s.degree = 3;
    const std::array steps{io::Offset{s.start.date, 37s}};
    const io::OffsetTable table{steps, std::chrono::year{2020} / 1 / 2};
    const std::array sources{trajectory::Source{a, 10, 1}, trajectory::Source{b, 11, 1}};
    const trajectory::Request req{s.start.to_tai(37s).value(), s.stop.to_tai(37s).value(), s.frame,
                                  6s};
    std::array<Interval, 4> rows{};
    std::array<screen::Cell, 1024> cells{};
    const auto run = [&] {
        const auto ledger = trajectory::normalize(sources, table, req).value();
        return contacts(ledger, sphere, options.refinement, rows, cells);
    };
    const auto actual = run();
    CHECK(actual && actual->intervals == 1 && !actual->unavailable &&
          check_interval(rows[0], cells) == 2);
    s.degree = 9;
    const auto unsupported = run();
    CHECK(unsupported && unsupported->intervals == 1 && unsupported->unavailable == 1 &&
          rows[0].status == Status::unsupported_interpolation);
    s.interpolation = "LINEAR";
    CHECK(trajectory::normalize(sources, table, req) ==
          std::unexpected(trajectory::Error::invalid_product));
    s.degree = 1;
    const auto chord = run();
    CHECK(chord && !chord->unavailable && check_interval(rows[0], cells) == 0);
    a = product(broken);
    const auto gap = run();
    CHECK(gap && gap->intervals == 3 && gap->unavailable == 1 &&
          rows[1].status == Status::missing_primary && !rows[1].motion);
}

/** @brief Enforce caller limits, frame restrictions, UTC conversion and finite geometry. */
void errors() {
    auto a = product(straight), b = product(parabola);
    std::array<Interval, 2> rows{};
    std::array<screen::Cell, 2> cells{};
    CHECK(!contacts({a, offsets}, {a, offsets}, sphere, options, rows, cells));
    CHECK(!contacts({a, offsets}, {b, offsets}, sphere, options, {}, cells));
    CHECK(!contacts({a, {}}, {b, offsets}, sphere, options, rows, cells));
    constexpr std::array wrong{37s, 38s}, invalid{37s, -1s};
    CHECK(!contacts({a, wrong}, {b, offsets}, sphere, options, rows, cells));
    CHECK(!contacts({a, invalid}, {b, invalid}, sphere, options, rows, cells));
    constexpr std::array reversed{37s, 30s};
    CHECK(!contacts({a, reversed}, {b, reversed}, sphere, options, rows, cells));
    auto shifted = options;
    shifted.max_spacing = 7s;
    const auto utc = contacts({a, wrong}, {b, wrong}, sphere, shifted, rows, cells);
    CHECK(utc && rows[0].motion && rows[0].motion->duration_s == 7.);
    auto bad_options = options;
    bad_options.frame = io::Frame::itrf;
    CHECK(!contacts({a, offsets}, {b, offsets}, sphere, bad_options, rows, cells));
    const auto no_cells = contacts({a, offsets}, {b, offsets}, sphere, options, rows, {});
    CHECK(no_cells && no_cells->unavailable == 1 &&
          rows[0].fault == screen::RefineError::no_storage);
    const auto limited = contacts({a, offsets}, {b, offsets}, sphere, options, rows, cells);
    CHECK(limited && limited->limited_cells > 0 && limited->cells == 2);
    CHECK(check_interval(rows[0], cells) == 1);
    const auto invalid_volume =
        contacts({a, offsets}, {b, offsets}, screen::Sphere{0.}, options, rows, cells);
    CHECK(invalid_volume && rows[0].fault == screen::RefineError::invalid_volume);
    auto single_a = a, single_b = b;
    for (auto* oem : {&single_a, &single_b}) {
        auto& block = oem->segments.front();
        block.samples.resize(1);
        block.stop = block.start;
    }
    constexpr std::array one{37s};
    const auto single = contacts({single_a, one}, {single_b, one}, sphere, options, rows, cells);
    CHECK(!single && single.error() == Error::no_interval);
    const auto point = contacts({single_a, one}, {b, offsets}, sphere, options, rows, cells);
    CHECK(point && point->unavailable == 1 && rows[0].status == Status::missing_primary);

    auto bad = a;
    bad.segments.front().samples.front().epoch = {};
    CHECK(!contacts({bad, offsets}, {b, offsets}, sphere, options, rows, cells));
    bad = a;
    bad.segments.front().samples.front().state.position_m[0] =
        std::numeric_limits<double>::quiet_NaN();
    CHECK(!contacts({bad, offsets}, {b, offsets}, sphere, options, rows, cells));
    bad = a;
    bad.segments.front().samples.front().state.velocity_m_s[0] = std::numeric_limits<double>::max();
    const auto overflow = contacts({bad, offsets}, {b, offsets}, sphere, options, rows, cells);
    CHECK(overflow && overflow->unavailable == 1 &&
          rows[0].status == Status::interpolation_failure);
}
} // namespace

/**
 * @brief Run the paired ephemeris tests.
 * @return Nonzero if any check fails.
 */
int main() {
    passes();
    unequal_grid();
    gaps();
    provider_profiles();
    linear_knot();
    cubic_window();
    linear_crossing(false, 0.);
    linear_crossing(true, 0.);
    linear_crossing(true, 20.);
    shared_profiles();
    errors();
    return finish();
}
