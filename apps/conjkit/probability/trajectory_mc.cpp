/**
 * @file trajectory_mc.cpp
 * @brief Read joint Gaussian loadings and report fixed-window collision estimates.
 * @author Watson
 */
#include "probability/trajectory_mc.hpp"
#include "probability/ensemble.hpp"
#include "inputs/trajectory.hpp"
#include "viewer/viewer.hpp"
#include "yaml_fields.hpp"

#include <iostream>
#include <utility>

namespace conjkit::case_io::pair {
namespace {
namespace mc = trajectory_mc;
using json::fail;
using json::number;
using json::q;

/// @brief Stable diagnostic for unavailable window estimates.
/// @param error Source, screening or estimation error.
/// @return Machine-readable reason.
std::string_view reason(mc::Error error) {
    switch (error) {
    case mc::Error::invalid_plan:
        return "invalid_plan";
    case mc::Error::incompatible_draw:
        return "incompatible_draw";
    case mc::Error::incomplete_coverage:
        return "incomplete_coverage";
    case mc::Error::invalid_factors:
        return "invalid_factors";
    case mc::Error::source_failure:
        return "source_failure";
    case mc::Error::unresolved_contact:
        return "unresolved_contact";
    case mc::Error::statistics_failure:
        return "statistics_failure";
    }
    std::unreachable();
}

/// @brief Interpret each CSV pair as one column of the whole-path error factor.
/// @param manifest YAML mode list with paths relative to the manifest.
/// @param inputs Nominal time basis and original frame.
/// @return Ordered joint columns in SI units.
std::vector<mc::Mode> read_modes(const json::Path& manifest, const Inputs& inputs) {
    const yaml::Document doc(manifest.string(), json::bytes(manifest));
    doc.root.object({"modes"});
    std::vector<mc::Mode> modes;
    for (const auto& item : doc.root["modes"].list()) {
        item.object({"primary", "secondary"});
        auto& mode = modes.emplace_back();
        for (unsigned role = 0; role < 2; ++role) {
            const auto& field = item[role ? "secondary" : "primary"];
            Object file;
            file.ephemeris = manifest.parent_path() / field.text();
            file.frame = inputs.ledger.request().frame;
            auto data = read_product(file, "factor");
            if (data.identity.format != ProductFormat::csv || data.relative != inputs.relative)
                field.fail("expected a CSV column with the nominal time convention");
            auto& s = std::get<trajectory::NativeProduct>(data.data).segments.front();
            const auto& first = inputs.ledger.tracks()[role].arcs.front();
            const auto profile = s.profile == trajectory::Profile::unspecified
                                     ? inputs.ledger.request().default_profile
                                     : s.profile;
            if (!s.covariances.empty() ||
                (first.status == trajectory::Status::available && profile != first.profile))
                field.fail(
                    "use the same position and velocity columns as the path, without covariance");
            mode[role] = std::move(s.samples);
        }
    }
    if (modes.empty()) doc.root["modes"].fail("empty mode list");
    return modes;
}

/// @brief Encode one row per external draw and diagnostics for failed generated draws.
/// @param o Requested method and publication settings.
/// @param plan Sampling design and physical threshold.
/// @param result Counts, uncertainty and unresolved trials.
/// @param ids Manifest labels, empty for generated trials.
/// @param relative Whether nanoseconds refer to elapsed time or the TAI epoch, if known.
/// @return Serialized evidence suitable for a saved or streamed report.
std::string report_mc(const Options& o, const mc::Plan& plan, const mc::Result& result,
                      const std::vector<std::string>& ids, std::optional<bool> relative) {
    json::List rows;
    std::size_t failed = plan.trials - result.outcomes.size();
    for (std::size_t i = 0; i < result.outcomes.size(); ++i) {
        const auto& hit = result.outcomes[i];
        if (!hit) ++failed;
        if (ids.empty() && hit) continue;
        rows.push_back(json::obj({{"id", ids.empty() ? json::integer(i) : q(ids[i])},
                                  {"hit", hit ? json::flag(*hit) : "null"},
                                  {"reason", hit ? "null" : q(reason(hit.error()))}}));
    }
    const auto& stats = result.statistics;
    const auto interval =
        stats ? json::list({number(stats->central.lower), number(stats->central.upper)}) : "null";
    const auto fraction = result.fraction ? number(*result.fraction) : "null";
    const std::string model = ids.empty() ? "joint_gaussian_factors" : "paired_realizations";
    json::Object data{{"schema", q("conjkit.trajectory-mc/v1")},
                      {"method", q(o.selection)},
                      {"event", q("any_contact")},
                      {"uncertainty", q(model)},
                      {"embedded_covariance_used", "false"},
                      {"radius_m", number(plan.combined.meters)},
                      {"trials", std::to_string(plan.trials)},
                      {"hits", std::to_string(result.hits)},
                      {"failed", std::to_string(failed)},
                      {"complete", json::flag(!result.reason)},
                      {"reason", result.reason ? q(reason(*result.reason)) : "null"},
                      {"iid", json::flag(plan.iid)},
                      {"time_basis", relative ? q(*relative ? "elapsed" : "TAI_1970") : "null"},
                      {"confidence", stats ? number(plan.confidence) : "null"},
                      {"fraction", fraction},
                      {"interval", interval},
                      {"one_sided_upper", stats ? number(stats->marginal.upper) : "null"},
                      {"results", json::list(rows)},
                      {"seed", ids.empty() ? json::integer(plan.seed) : "null"},
                      {"modes", std::to_string(plan.modes)},
                      {"max_gap_s", number(o.max_gap.count() / 1.e9)}};
    if (result.window) {
        data["frame"] = q(result.frame == ReferenceFrame::gcrf ? "GCRF" : "EME2000");
        data["begin_ns"] = json::integer(result.window->earliest().tai_ns);
        data["end_ns"] = json::integer(result.window->latest().tai_ns);
    }
    const auto encoded = json::obj(data);
    if (o.output) {
        const auto csv =
            "method,trials,hits,failed,fraction,lower_95,upper_95\n" + o.selection + "," +
            std::to_string(plan.trials) + "," + std::to_string(result.hits) + "," +
            std::to_string(failed) + "," + (result.fraction ? fraction : "") + "," +
            (stats ? number(stats->central.lower) + "," + number(stats->central.upper) : ",") +
            "\n";
        publish_report(*o.output, {{"pc.json", encoded}, {"summary.csv", csv}}, encoded, o.html);
    }
    return encoded;
}
} // namespace

int window_mc(Options& o, const json::Path& factors, bool iid) {
    const auto a = o.objects[0].radius_m, b = o.objects[1].radius_m;
    if (!a || !b || !std::isfinite(*a + *b))
        fail(2, "provide both physical radii with a finite sum");
    mc::Plan plan{.trials = o.trials, .seed = o.seed, .combined = {*a + *b}, .iid = iid};
    Ensemble draws;
    std::optional<bool> relative;
    if (o.selection == "ensemble") {
        draws = read_ensemble(o.objects[0].ephemeris, o);
        plan.trials = draws.ids.size();
    } else {
        plan.iid = true;
        try {
            const auto inputs = load_inputs(o.objects, o.max_gap, o.window);
            relative = inputs.relative;
            if (!inputs.full) fail(4, "requested window exceeds trajectory coverage");
            auto modes = read_modes(factors, inputs);
            plan.modes = modes.size();
            auto source = mc::gaussian(inputs.ledger, std::move(modes));
            if (!source) {
                if (source.error() == mc::Error::incomplete_coverage)
                    fail(4, "unavailable state interval");
                fail(
                    2,
                    "each mode must match the original knots on one continuous segment per object");
            }
            draws.source = std::move(*source);
        } catch (const Diagnostic& d) {
            if (d.code != 4) throw;
            mc::Result unavailable{};
            unavailable.reason = mc::Error::incomplete_coverage;
            const auto text = report_mc(o, plan, unavailable, {}, relative);
            std::cout << (o.json ? text : d.message) << '\n';
            return 4;
        }
    }
    const auto result = mc::run(plan, draws.source);
    if (!result) fail(2, "invalid sampling plan, supply 1 through 1000000 draws");
    if (!draws.ids.empty()) relative = draws.relative();
    const auto text = report_mc(o, plan, *result, draws.ids, relative);
    if (o.json)
        std::cout << text << '\n';
    else {
        std::cout << "Window contact (" << o.selection << ")\n";
        if (result->reason)
            std::cout << "Estimate unavailable (" << reason(*result->reason) << ")\n";
        else
            std::cout << result->hits << " / " << plan.trials << " draws with contact, fraction "
                      << *result->fraction << '\n';
        if (result->statistics)
            std::cout << "95% binomial interval [" << result->statistics->central.lower << ", "
                      << result->statistics->central.upper << "]\n";
        if (o.explain)
            std::cout << (draws.ids.empty() ? "One Gaussian draw per mode spans both paths. "
                                            : "Each manifest row supplies a joint realization. ")
                      << "Embedded covariance is unused. Each pair counts at most once.\n"
                      << (plan.iid ? "Intervals cover sampling uncertainty only.\n"
                                   : "Descriptive fraction only. Use --iid only for independent, "
                                     "identically distributed trials.\n");
    }
    return result->reason ? 4 : 0;
}
} // namespace conjkit::case_io::pair
