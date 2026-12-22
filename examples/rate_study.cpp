/**
 * @file rate_study.cpp
 * @brief Cross-check three ground methods on an isolated straight-line pass.
 * @author Watson
 */
#include <conjkit/pc.hpp>
#include <conjkit/sequence.hpp>
#include <algorithm>
#include <cmath>
#include <utility>
#include <cstdio>
#include <string_view>

using namespace conjkit;

/// @brief Compare an infinite-plane probability, a time reduction and a finite time history.
/// @param argc Argument count.
/// @param argv An optional --csv flag emits the refined time grid instead of the summary.
/// @return Zero on agreement with the independent isotropic disk formula.
int main(int argc, char** argv) {
    const bool csv = argc == 2 && std::string_view(argv[1]) == "--csv";
    if (argc != 1 && !csv) return 2;
    constexpr Covariance3 identity{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    constexpr rates::Arc arc{{{{0, 0, 0}, {1, 0, 0}}, identity}};
    constexpr HardBodyRadius radius{1.};
    constexpr auto model = rates::Probability::single_entry;
    const double exact = -std::expm1(-.5);
    std::optional<double> plane;
    std::optional<rates::History> history;
    sequence::Plan plan;
    // Force integration to exercise all three methods independently of the first estimate.
    plan.integral = sequence::Mode::force;
    plan.usage = sequence::applicability({-10, 10}, 3600, 0, false);
    sequence::Engines methods;
    methods.plane = [&]() {
        const auto d = pc::disk({{0, 0}, 1, 0, 1}, radius);
        if (d) plane = d->probability;
        return plane;
    };
    methods.reduction = [&]() -> std::optional<sequence::Reduction> {
        const auto reduced = rates::hall_2d(arc, radius, {}, model);
        if (!reduced || !plane) return {};
        const auto difference = sequence::disagreement(reduced->evidence.nc, *plane);
        if (!difference) return {};
        const auto half_width = 8.31 * reduced->sigma_time_s;
        const sequence::Indicators usage{2 * half_width / 3600,
                                         (std::abs(reduced->mean_time_s) + half_width) / 3600,
                                         *difference};
        return sequence::Reduction{reduced->evidence, usage, sequence::Code::reduced_full, plane};
    };
    methods.integral = [&](bool wide) -> std::optional<sequence::Integral> {
        const double end = wide ? 20. : 10.;
        auto result =
            rates::integrate(arc, {-end, end}, radius,
                             {.max_step_s = .25, .relative_tolerance = 1e-8, .probability = model});
        if (!result || result->peaks.size() != 1 || result->peaks.front().boundary ||
            !result->evidence.pc || result->evidence.nc <= 0)
            return {};
        history = std::move(*result);
        // Measure the width above one millionth of the peak for this demonstration only.
        double first = end, last = -end;
        for (const auto& point : history->samples) {
            if (point.rate.per_s >= history->peaks.front().per_s * 1e-6) {
                first = std::min(first, point.time_s);
                last = std::max(last, point.time_s);
            }
        }
        return sequence::Integral{history->evidence,
                                  {(last - first) / 3600,
                                   std::max(std::abs(first), std::abs(last)) / 3600,
                                   history->refinement_delta / history->evidence.nc}};
    };
    auto trace = sequence::run(plan, methods);
    if (!trace || !trace->first || !trace->reduction || !trace->integral || !trace->pc ||
        !history || trace->adopted != sequence::Code::integrated || trace->review)
        return 1;
    if (csv) {
        std::puts("time_s,rate_per_s,refinement_delta,order,nodes");
        for (const auto& p : history->samples)
            std::printf("%.17g,%.17g,%.17g,%u,%zu\n", p.time_s, p.rate.per_s,
                        p.rate.refinement_delta, p.rate.order, p.rate.nodes);
    } else {
        std::printf("plane=%.12g reduced_nc=%.12g integrated_nc=%.12g pc=%.12g peak_s=%.6g\n",
                    *trace->first, trace->reduction->estimate.nc, trace->integral->estimate.nc,
                    *trace->pc, history->peaks.front().time_s);
    }
    return std::abs(*trace->first - exact) > 1e-12 ||
           std::abs(trace->reduction->estimate.nc - exact) > 1e-11 ||
           std::abs(*trace->pc - exact) > 1e-8;
}
