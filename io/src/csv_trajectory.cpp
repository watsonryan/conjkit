/**
 * @file csv_trajectory.cpp
 * @brief Read CSV state and covariance series and convert written times exactly.
 * @author Watson
 */
#include "epoch_text.hpp"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <locale>
#include <sstream>

namespace conjkit::io {
namespace {
using namespace std::chrono;
/// @brief Non-owning CSV cell or input line.
using Text = std::string_view;
namespace tr = trajectory;

/// @brief Strip field padding and a terminal carriage return on CRLF files.
/// @param value Untrimmed line or field.
/// @return Borrowed text without edge whitespace.
Text trim(Text value) {
    const auto start = value.find_first_not_of(" \t\r");
    return start == Text::npos ? Text{}
                               : value.substr(start, value.find_last_not_of(" \t\r") - start + 1);
}

/// @brief Consume one unquoted column without accepting empty or surplus cells.
struct Row {
    Text rest;        ///< Unparsed cells including separators.
    std::size_t line; ///< One-based source line.

    /// @return Next nonempty column.
    Text take() {
        const auto comma = rest.find(',');
        const auto value = trim(rest.substr(0, comma));
        if (value.empty() || (comma != Text::npos && comma + 1 == rest.size()))
            detail::fail(line, "missing CSV field");
        rest = comma == Text::npos ? Text{} : rest.substr(comma + 1);
        return value;
    }

    /// @return Finite SI value under a fixed decimal locale.
    double number() {
        const auto cell = take();
        std::istringstream in{std::string(cell)};
        in.imbue(std::locale::classic());
        double value{};
        if (!(in >> value) || !in.eof() || !std::isfinite(value) ||
            (value == 0. &&
             cell.substr(0, cell.find_first_of("Ee")).find_first_of("123456789") != Text::npos))
            detail::fail(line, "invalid Cartesian value");
        return value;
    }
};

/// @brief Upper triangle of a Cartesian position covariance in square meters.
constexpr Text position_columns = "xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2";
/// @brief Dimension order is X,Y,Z,VX,VY,VZ, with one-based indices.
constexpr Text full_columns = "c11,c21,c22,c31,c32,c33,c41,c42,c43,c44,c51,c52,c53,c54,c55,"
                              "c61,c62,c63,c64,c65,c66";

/// @brief Read exactly the supplied symmetric covariance without padding the position block.
/// @param[in,out] row Unconsumed covariance columns.
/// @param full True for the 21 lower-triangle entries of a full state covariance.
/// @return Position or full-state matrix in Cartesian SI units.
CartesianCovariance covariance(Row& row, bool full) {
    if (full) {
        Covariance6 matrix{};
        for (unsigned i = 0; i < 6; ++i)
            for (unsigned j = 0; j <= i; ++j)
                matrix[i][j] = matrix[j][i] = row.number();
        return matrix;
    }
    Covariance3 matrix{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = i; j < 3; ++j)
            matrix[i][j] = matrix[j][i] = row.number();
    return matrix;
}

/// @brief Read one continuous track or an independently timed covariance series.
/// @param data Original CSV bytes.
/// @param frame Common inertial axes of states and Cartesian covariance.
/// @param table Pinned UTC schedule for a utc column.
/// @param sidecar Expect time and covariance columns only.
/// @param[out] elapsed True for elapsed seconds from a shared origin.
/// @return Ordered SI samples with their interpolation profile.
tr::NativeSegment csv(Text data, ReferenceFrame frame, OffsetTable table, bool sidecar,
                      bool& elapsed) {
    tr::NativeSegment segment;
    segment.frame = frame;
    Text uncertainty;
    std::optional<Clock> clock;
    std::optional<Instant> previous;
    for (std::size_t line = 1; !data.empty(); ++line) {
        const auto end = data.find('\n');
        const auto text = trim(data.substr(0, end));
        data = end == Text::npos ? Text{} : data.substr(end + 1);
        if (text.empty() || text.starts_with('#')) continue;
        Row row{text, line};
        if (!clock) {
            const auto name = row.take();
            if (name != "t_s" && name != "tai_ns" && name != "utc")
                detail::fail(line, "expected t_s, tai_ns or utc as first column");
            clock = name == "t_s" ? Clock::elapsed_s : name == "utc" ? Clock::utc : Clock::tai_ns;
            elapsed = clock == Clock::elapsed_s;
            if (!sidecar) {
                if (row.take() != "x_m" || row.take() != "y_m" || row.take() != "z_m")
                    detail::fail(line, "expected x_m,y_m,z_m");
                segment.profile = tr::Profile::linear;
                if (!row.rest.empty()) {
                    if (row.take() != "vx_mps" || row.take() != "vy_mps" || row.take() != "vz_mps")
                        detail::fail(line, "expected vx_mps,vy_mps,vz_mps");
                    // A velocity column supplies a derivative without declaring an interpolator.
                    segment.profile = tr::Profile::unspecified;
                }
            }
            uncertainty = row.rest;
            if ((sidecar || !uncertainty.empty()) && uncertainty != full_columns &&
                uncertainty != position_columns)
                detail::fail(line, "expected six position covariance or 21 lower triangle columns");
            continue;
        }
        const auto t = detail::epoch(*clock, row.take(), table, line);
        if (previous && t <= *previous) detail::fail(line, "epochs must increase strictly");
        previous = t;
        if (!sidecar) {
            CartesianState state{};
            for (auto& x : state.position_m)
                x = row.number();
            if (segment.profile == tr::Profile::unspecified)
                for (auto& x : state.velocity_mps)
                    x = row.number();
            segment.samples.push_back({t, state});
        }
        if (!uncertainty.empty())
            segment.covariances.push_back({t, frame, covariance(row, uncertainty == full_columns)});
        if (!row.rest.empty()) detail::fail(line, "unexpected CSV columns");
    }
    if (!previous || (!sidecar && segment.samples.size() < 2))
        detail::fail(0, sidecar ? "needs covariance data" : "needs at least two states");
    return segment;
}
} // namespace

namespace detail {
std::string utc_error(OffsetTable table) {
    if (table.changes.empty()) return "expected valid UTC";
    const auto date = [](year_month_day day) {
        std::ostringstream out;
        out.imbue(std::locale::classic());
        out << std::setfill('0') << std::setw(4) << int(day.year()) << '-' << std::setw(2)
            << unsigned(day.month()) << '-' << std::setw(2) << unsigned(day.day());
        return out.str();
    };
    return "expected valid UTC in [" + date(table.changes.front().effective) + ", " +
           date(table.end) + ")";
}

Instant epoch(Clock clock, std::string_view field, OffsetTable table, std::size_t line,
              std::string_view context) {
    const std::string where(context);
    if (clock == Clock::utc) {
        const auto label = parse_utc_label(field, table);
        if (!label) fail(line, where + utc_error(table));
        const auto instant = resolve(*label, table);
        if (!instant) fail(line, where + utc_error(table));
        return *instant;
    }
    std::string digits(field);
    if (clock == Clock::elapsed_s) {
        const auto dot = digits.find('.');
        const auto fraction = dot == Text::npos ? 0 : digits.size() - dot - 1;
        if (dot != Text::npos) {
            if (fraction == 0 || fraction > 9 ||
                digits.find_first_not_of("0123456789", dot + 1) != Text::npos)
                fail(line, where + "expected decimal seconds with up to nine fractional digits");
            digits.erase(dot, 1);
        }
        if (digits.empty() || digits == "-") fail(line, where + "missing time");
        digits.append(9 - fraction, '0');
    }
    std::int64_t ns{};
    const auto end = digits.data() + digits.size();
    const auto [last, ec] = std::from_chars(digits.data(), end, ns);
    if (ec != std::errc{} || last != end) fail(line, where + "invalid or out-of-range timestamp");
    return {ns};
}
} // namespace detail

Parsed<Instant> parse_epoch(Clock clock, std::string_view text, OffsetTable table) try {
    return detail::epoch(clock, text, table, 0);
} catch (const ParseError& e) {
    return std::unexpected(e);
}

std::optional<Utc> utc_label(Instant instant, OffsetTable table) {
    const auto changes = table.changes;
    const auto next = std::ranges::upper_bound(changes, instant, {}, [](Offset change) {
        return Instant{duration_cast<nanoseconds>(sys_days(change.effective).time_since_epoch() +
                                                  change.tai_minus_utc)
                           .count()};
    });
    if (next == changes.begin()) return {};
    const auto time =
        sys_time<nanoseconds>{nanoseconds{instant.tai_ns} - (next - 1)->tai_minus_utc};
    auto date = floor<days>(time);
    // During a positive leap the old offset still applies through 23:59:60.
    if (next != changes.end() && date == sys_days(next->effective)) date -= days{1};
    const Utc label{year_month_day(date), time - date};
    const auto check = resolve(label, table);
    if (!check || *check != instant) return {};
    return label;
}

Parsed<CsvTrajectory> parse_csv_trajectory(std::string_view bytes, ReferenceFrame frame,
                                           OffsetTable table) try {
    CsvTrajectory result{};
    result.segment = csv(bytes, frame, table, false, result.elapsed);
    return result;
} catch (const ParseError& e) {
    return std::unexpected(e);
}

Parsed<CsvCovariance> parse_csv_covariance(std::string_view bytes, ReferenceFrame frame,
                                           OffsetTable table) try {
    CsvCovariance result{};
    result.rows = std::move(csv(bytes, frame, table, true, result.elapsed).covariances);
    return result;
} catch (const ParseError& e) {
    return std::unexpected(e);
}
} // namespace conjkit::io
