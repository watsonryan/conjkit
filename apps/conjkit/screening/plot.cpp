/**
 * @file plot.cpp
 * @brief Draw the relative range over the overlap and zoom in on the closest resolved visit.
 * @author Watson
 */
#include "screening/report.hpp"
#include "inputs/trajectory.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <sstream>

namespace conjkit::case_io::pair {
namespace {
/// @brief Seconds from a selected integer origin, preserving small local intervals.
/// @param t Sample or event time.
/// @param origin Common epoch or TCA.
/// @return Signed seconds.
double seconds(Instant t, Instant origin) {
    if (t < origin) return -seconds(origin, t);
    return double(std::uint64_t(t.tai_ns) - std::uint64_t(origin.tai_ns)) * 1.e-9;
}

/// @brief Evaluate the nominal relative cubic for display only.
/// @param a Primary interpolant.
/// @param b Secondary interpolant.
/// @param u Fraction of the restricted interval.
/// @return Separation in meters.
double range(const trajectory::Arc& a, const trajectory::Arc& b, double u) {
    Vec3 d{};
    for (unsigned i = 0; i < 3; ++i) {
        std::array<double, 4> p{};
        for (unsigned j = 0; j < 4; ++j)
            p[j] = b.control_m[j][i] - a.control_m[j][i];
        for (unsigned n = 3; n > 0; --n)
            for (unsigned j = 0; j < n; ++j)
                p[j] = std::lerp(p[j], p[j + 1], u);
        d[i] = p[0];
    }
    return std::hypot(d[0], d[1], d[2]);
}

/// @brief Plot one interval, separating unavailable spans and marking the actual TCA estimates.
/// @param out SVG buffer.
/// @param ledger Normalized trajectories.
/// @param result Retained visits including unavailable geometry.
/// @param radius Screening sphere in meters.
/// @param zoom Visit for a second panel, or null for the complete interval.
/// @param width Interior plot width in viewBox units.
void panel(std::ostream& out, const trajectory::Ledger& ledger, const pair_screen::Result& result,
           double radius, const pair_screen::Visit* zoom, double width) {
    const auto grid = ledger.edges();
    const auto origin = zoom ? display_time(*zoom) : grid.front();
    auto lo = seconds(grid.front(), origin), hi = seconds(grid.back(), origin);
    if (zoom) {
        const auto span =
            1.5 * std::max({-seconds(zoom->begin, origin), seconds(zoom->end, origin), 1.e-8});
        lo = std::max(lo, -span);
        hi = std::min(hi, span);
    }
    constexpr double height = 202.;
    auto x = [&](double t) { return width * ((t - lo) / (hi - lo)); };
    double peak = radius;
    std::vector<std::pair<double, double>> points;
    std::vector<std::pair<double, double>> markers;
    std::vector<std::pair<double, double>> gaps;
    for (const auto& v : result.visits) {
        if (!v.tca || !v.miss_m) continue;
        const auto t = seconds(display_time(v), origin);
        if (t >= lo && t <= hi) markers.emplace_back(t, *v.miss_m);
    }
    auto marker = markers.begin();
    for (std::size_t i = 0; i + 1 < grid.size(); ++i) {
        const auto a = seconds(grid[i], origin), b = seconds(grid[i + 1], origin);
        if (a >= hi || b <= lo || b <= a) continue;
        const auto first = std::max(a, lo), last = std::min(b, hi);
        const auto& p = ledger.tracks()[0].arcs[i];
        const auto& q = ledger.tracks()[1].arcs[i];
        if (p.status != trajectory::Status::available ||
            q.status != trajectory::Status::available) {
            gaps.emplace_back(first, last);
            points.emplace_back(first, -1.);
            continue;
        }
        const auto count = std::max(1, int(std::ceil(2. * (x(last) - x(first)))));
        for (int k = 0; k <= count; ++k) {
            const auto t = std::lerp(first, last, double(k) / count);
            while (marker != markers.end() && marker->first < t)
                points.push_back(*marker++);
            const auto r = range(p, q, (t - a) / (b - a));
            if (std::isfinite(r)) {
                peak = std::max(peak, r);
                points.emplace_back(t, r);
            } else
                points.emplace_back(t, -1.);
        }
    }
    auto y = [&](double value) { return height * (1. - .94 * (value / peak)); };
    out << "<text x='0' y='-18' font-weight='bold'>"
        << (zoom ? "(b) Closest resolved visit" : "(a) Common time span") << "</text>";
    for (const auto& [from, to] : gaps)
        out << "<rect x='" << x(from) << "' width='" << x(to) - x(from) << "' height='" << height
            << "' fill='#d6dbe0'/>";
    // Round tick spacing independently of the limits so narrow windows keep a zero-time tick.
    const auto ticks = [&](double low, double high, bool horizontal) {
        const auto span = high - low;
        const double base = std::pow(10., std::floor(std::log10(span)) - 1.);
        if (!(base > 0.)) return;
        const auto target = (span / base) / 5.;
        double step = base;
        for (double factor : {2., 2.5, 5., 10., 20.}) {
            step = factor * base;
            if (factor >= target) break;
        }
        for (int i = 0; i <= 6; ++i) {
            const auto value = (std::ceil(low / step) + i) * step;
            if (!std::isfinite(value) || value > high) break;
            if (horizontal)
                out << "<path stroke='#dce1e5' d='M" << x(value) << " 0v" << height << "'/>"
                    << "<text text-anchor='middle' x='" << x(value) << "' y='221'>";
            else
                out << "<path stroke='#dce1e5' d='M0 " << y(value) << "h" << width << "'/>"
                    << "<text x='-9' y='" << y(value) + 4 << "' text-anchor='end'>";
            out << std::setprecision(4) << value << "</text>" << std::setprecision(8);
        }
    };
    out << "<g font-size='11'>";
    ticks(lo, hi, true);
    ticks(0., peak, false);
    out << "</g>";
    out << "<path d='M0 0V" << height << "H" << width << "' stroke='#263648' fill='none'/>"
        << "<text text-anchor='middle' x='" << width / 2 << "' y='246'>Seconds from "
        << (zoom ? "estimated TCA" : "overlap start") << "</text>"
        << "<text text-anchor='middle' transform='translate(-68 101) rotate(-90)'>Range (m)</text>"
        << "<path stroke='#ae5c00' stroke-width='1.6' stroke-dasharray='7 4' d='M0 " << y(radius)
        << "h" << width << "'/>";
    if (result.combined)
        out << "<path stroke='#9e2547' stroke-width='1.8' stroke-dasharray='2 3' d='M0 "
            << y(result.combined->meters) << "h" << width << "'/>";
    out << "<path fill='none' stroke='#105580' stroke-width='1.8' stroke-linejoin='round' d='";
    bool move = true;
    for (const auto& [t, r] : points) {
        if (r < 0.) {
            move = true;
            continue;
        }
        out << (move ? 'M' : 'L') << x(t) << ' ' << y(r);
        move = false;
    }
    out << "'/>";
    for (const auto& [t, r] : markers)
        out << "<circle fill='#105580' stroke='white' stroke-width='1.2' r='4.3' cx='" << x(t)
            << "' cy='" << y(r) << "'/>";
}
} // namespace

std::string plot(const Options& options, const Inputs& inputs, const pair_screen::Result& result,
                 bool finished) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    const auto radius = options.request.sphere.radius_m;
    const pair_screen::Visit* closest = nullptr;
    for (const auto& v : result.visits)
        if (v.miss_m && v.tca && (!closest || *v.miss_m < *closest->miss_m)) closest = &v;
    out << R"(<svg xmlns="http://www.w3.org/2000/svg" width="840" height="380" viewBox="0 0 840 380">
<title>Nominal center-to-center range and screening thresholds</title>
<rect width="840" height="380" fill="white"/>
<g font-family="Helvetica,Arial,sans-serif" font-size="13" fill="#1d2935">
<path stroke="#105580" stroke-width="2" d="M42 22h26"/>
<text x="74" y="26">Range</text>
<path stroke="#ae5c00" stroke-dasharray="7 4" stroke-width="2" d="M146 22h26"/>
<text x="178" y="26">Screen )"
        << radius << " m</text>";
    if (result.combined)
        out << "<path stroke='#9e2547' stroke-dasharray='2 3' stroke-width='2' d='M332 22h26'/>"
            << "<text x='364' y='26'>HBR " << result.combined->meters << " m</text>";
    if (closest)
        out << "<circle fill='#105580' cx='523' cy='22' r='4'/><text x='535' y='26'>Estimated "
               "TCA</text>";
    if (result.coverage.missing)
        out << "<rect x='676' y='16' width='13' height='12' fill='#d6dbe0'/><text x='695' "
               "y='26'>Missing states</text>";
    out << "<g transform='translate(89 84)'>";
    panel(out, inputs.ledger, result, radius, nullptr, closest ? 292 : 712);
    if (closest) {
        out << "</g><g transform='translate(509 84)'>";
        panel(out, inputs.ledger, result, radius, closest, 292);
    }
    out << "</g><path d='M38 345H801' stroke='#dce1e5'/><text x='38' y='366' font-size='12'>";
    if (!inputs.relative) {
        const auto t = inputs.ledger.edges().front();
        out << "Start  " << utc_label(t).value_or(std::to_string(t.tai_ns) + " ns TAI");
    } else
        out << "Elapsed time from shared origin   " << seconds(inputs.ledger.edges().front(), {0})
            << " s";
    if (closest)
        out << "</text><text x='365' y='366' font-size='12'>Closest resolved miss   "
            << std::setprecision(5) << *closest->miss_m << " m";
    out << "</text><text text-anchor='end' x='801' y='366' font-size='12'>";
    if (!inputs.full)
        out << (finished ? "Window clipped" : "Incomplete (window clipped)");
    else if (!result.complete)
        out << "Incomplete coverage";
    else
        out << (finished ? "Screen complete" : "Incomplete assessment");
    out << "</text></g></svg>\n";
    return out.str();
}
} // namespace conjkit::case_io::pair
