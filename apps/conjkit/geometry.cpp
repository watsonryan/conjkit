/**
 * @file geometry.cpp
 * @brief Report original trajectory sampling, usable coverage and minimum separation.
 * @author Watson
 */
#include "geometry.hpp"
#include "screen_input.hpp"
#include "closest.hpp"
#include "json.hpp"
#include "yaml_fields.hpp"
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <type_traits>

namespace conjkit::case_io::pair {
namespace {
namespace tr = trajectory;
namespace ps = pair_screen;
using json::fail;
using json::flag;
using json::integer;
using json::number;
using json::q;

/// @brief Describe only the options used for geometric diagnostics.
/// @param inspect True for one source, false for a closest-approach search.
void usage(bool inspect) {
    if (inspect)
        std::cout << "conjkit inspect FILE [--covariance FILE] [options]\n"
                     "Show spacecraft identifiers, sample spacing, frame, covariance and gaps.\n";
    else
        std::cout << "conjkit closest A B [options]\n"
                     "Estimate the minimum center distance over all usable intervals.\n"
                     "No screening radius, hard-body radius or covariance is required.\n";
    std::cout << R"(
  --frame GCRF|EME2000      CSV axes (default GCRF) or required OEM/OCM frame
  --max-gap-s S             Maximum original sample spacing in seconds (default 60)
  --start TIME              Inclusive lower bound on the selected interval
  --stop TIME               Inclusive upper bound on the selected interval
  --require-full-coverage   Return exit 4 for clipping (needs --start or --stop)
  --config FILE             Apply reusable settings
  --quiet                   Suppress routine text
  --explain                 Include assumptions and advice
  --json                    Write a machine-readable result

Supply CSV, OEM or KVN OCM files. Use decimal seconds for elapsed CSV times and
UTC timestamps for absolute inputs. Gaps remain incomplete with exit 4.
)";
}

/// @brief Resolve direct-file options before reading a product.
/// @param inspect Whether to expect a single file and optional covariance.
/// @param args Arguments after the command name.
/// @return Checked input paths, coverage policy and display choices.
Options parse(bool inspect, std::span<const std::string> args) {
    Options options;
    std::set<std::string_view> seen;
    std::size_t count{};
    for (std::size_t i = 0; i < args.size(); ++i) {
        const auto& key = args[i];
        if (!key.starts_with("--")) {
            if (count == options.objects.size()) fail(2, "too many input paths");
            options.objects[count++].ephemeris = key;
            continue;
        }
        if (!seen.insert(key).second) fail(2, "duplicate option " + key);
        const auto value = [&]() -> const std::string& {
            if (++i == args.size() || args[i].empty() || args[i].starts_with("--"))
                fail(2, "missing value for " + key);
            return args[i];
        };
        if (key == "--json")
            options.json = true;
        else if (key == "--explain")
            options.explain = true;
        else if (key == "--require-full-coverage")
            options.window.require_full = true;
        else if (key == "--start")
            options.window.start = value();
        else if (key == "--stop")
            options.window.stop = value();
        else if (key == "--frame")
            options.objects[0].frame = options.objects[1].frame = frame(value());
        else if (key == "--max-gap-s") {
            yaml::Field field;
            field.path = key;
            field.value = value();
            options.max_gap = gap(field.real(true));
        } else if (inspect && key == "--covariance")
            options.objects[0].covariance = value();
        else
            fail(2, "unknown option " + key);
    }
    if (count != (inspect ? 1u : 2u))
        fail(2, inspect ? "supply one trajectory" : "supply two trajectories");
    if (options.window.require_full && options.window.start.empty() && options.window.stop.empty())
        fail(2, "--require-full-coverage needs --start or --stop");
    return options;
}

/// @brief Counts and spacings before clipping or splitting at covariance epochs.
struct Sampling {
    std::size_t segments{};    ///< Original provider segments.
    std::size_t samples{};     ///< Original Cartesian samples.
    std::size_t covariances{}; ///< Embedded or attached covariance records.
    std::uint64_t shortest{std::numeric_limits<std::uint64_t>::max()}; ///< Minimum in ns.
    std::uint64_t longest{}; ///< Maximum in ns, excluding breaks between OEM segments.
};

/// @brief Compute statistics on original samples within each provider segment.
/// @param product Entire source, including any interpolation padding.
/// @return State and covariance counts and extrema of original state spacing.
Sampling sampling(const Product& product) {
    Sampling result;
    std::visit(
        [&](const auto& source) {
            result.segments = source.segments.size();
            for (const auto& segment : source.segments) {
                result.samples += segment.samples.size();
                result.covariances += segment.covariances.size();
                std::optional<Instant> previous;
                for (const auto& sample : segment.samples) {
                    Instant t;
                    if constexpr (std::is_same_v<decltype(sample.epoch), Instant>)
                        t = sample.epoch;
                    else
                        t = absolute_utc(sample.epoch);
                    if (previous) {
                        const auto ns = ps::detail::elapsed(*previous, t);
                        result.shortest = std::min(result.shortest, ns);
                        result.longest = std::max(result.longest, ns);
                    }
                    previous = t;
                }
            }
        },
        product.data);
    return result;
}

/// @brief Geometry evidence on the requested overlap.
struct Review {
    std::vector<ps::Gap> gaps;               ///< Unavailable or numerically unresolved spans.
    std::size_t available{};                 ///< Number of usable grid intervals.
    std::optional<ps::detail::Closest> best; ///< Earliest minimum on available spans.
};

/// @brief Inspect every original support, searching paired intervals independently.
/// @param ledger One or two normalized tracks in a common window.
/// @return Coverage gaps and the best available pair estimate.
Review review(const tr::Ledger& ledger) {
    Review result;
    const auto grid = ledger.edges();
    const auto tracks = ledger.tracks();
    for (std::size_t i = 0; i + 1 < grid.size(); ++i) {
        std::string_view why;
        for (const auto& track : tracks) {
            why = ps::detail::status_reason(track.arcs[i].status);
            if (!why.empty()) break;
        }
        if (why.empty() && tracks.size() == 2) {
            const auto point =
                ps::detail::closest(tracks[0].arcs[i], tracks[1].arcs[i], grid[i], grid[i + 1]);
            if (!point)
                why = point.error();
            else if (!result.best || (point->squared - result.best->squared).hi < 0.)
                result.best = *point;
        }
        if (why.empty())
            ++result.available;
        else if (!result.gaps.empty() && result.gaps.back().end == grid[i] &&
                 result.gaps.back().reason == why)
            result.gaps.back().end = grid[i + 1];
        else
            result.gaps.push_back({grid[i], grid[i + 1], why});
    }
    return result;
}

/// @brief Summarize original sampling and normalized interpolation support separately.
/// @param product Complete source for counts and spacing statistics.
/// @param track Normalized interpolation and covariance support in the selected interval.
/// @param[in,out] row Machine-readable result.
/// @param[out] text Human-readable summary.
void inspection(const Product& product, const tr::Track& track, json::Object& row,
                std::ostream& text) {
    const auto counts = sampling(product);
    const auto& identity = product.identity;
    const auto format = identity.format == ProductFormat::ocm   ? "OCM"
                        : identity.format == ProductFormat::oem ? "OEM"
                                                                : "CSV";
    const auto covariance =
        std::ranges::count(track.arcs, tr::Status::available, &tr::Arc::covariance_status);
    std::set<std::string_view> profiles;
    for (const auto& arc : track.arcs) {
        if (arc.profile == tr::Profile::linear) profiles.insert("linear");
        if (arc.profile == tr::Profile::cubic) profiles.insert("cubic_hermite");
        if (arc.profile == tr::Profile::unsupported) profiles.insert("unsupported");
    }
    json::List methods;
    text << product.id << "   " << format << "   Segments " << counts.segments << "   States "
         << counts.samples << "\nInterpolation";
    if (profiles.empty()) text << " unavailable";
    for (auto profile : profiles) {
        text << ' ' << profile;
        methods.push_back(q(profile));
    }
    const auto shortest = static_cast<double>(counts.shortest) / 1.e9;
    const auto longest = static_cast<double>(counts.longest) / 1.e9;
    if (counts.longest) text << "   original step " << shortest << " to " << longest << " s";
    text << "\nCovariance samples " << counts.covariances << "   3x3 " << track.position_covariances
         << "   6x6 " << track.state_covariances << "   supported intervals " << covariance << '/'
         << track.arcs.size() << '\n';
    row["id"] = q(product.id);
    row["format"] = q(format);
    const auto keys = identity.keys();
    const auto basis = !keys.international.empty() ? "international_designator"
                       : keys.local.empty()        ? "unavailable"
                       : identity.catalog.empty()  ? "provider_id"
                                                   : "catalog_id";
    row["identity_basis"] = q(basis);
    text << "Identity evidence " << basis << '\n';
    const auto show = [&](const char* key, const char* label, const std::string& value) {
        row[key] = value.empty() ? "null" : q(value);
        if (!value.empty()) text << label << ' ' << value << '\n';
    };
    show("originator", "Originator", identity.originator);
    show("catalog", "Catalog", identity.catalog);
    show("object_name", "Object name", identity.name);
    show("international_designator", "International designator",
         identity.format == ProductFormat::oem ? keys.international : identity.international);
    if (identity.format == ProductFormat::ocm) {
        row["od_epoch_ns"] = product.od_epoch ? integer(product.od_epoch->tai_ns) : "null";
        if (product.od_epoch) {
            const auto label = utc_label(*product.od_epoch).value();
            row["od_epoch_utc"] = q(label);
            text << "OD epoch " << label << '\n';
        }
    }
    row["segments"] = std::to_string(counts.segments);
    row["samples"] = std::to_string(counts.samples);
    row["covariances"] = std::to_string(counts.covariances);
    row["covariance_dimensions"] = covariance_dimensions(track);
    row["position_covariances"] = std::to_string(track.position_covariances);
    row["state_covariances"] = std::to_string(track.state_covariances);
    row["covariance_intervals"] = std::to_string(covariance);
    row["min_step_s"] = counts.longest ? number(shortest) : "null";
    row["max_step_s"] = counts.longest ? number(longest) : "null";
    row["interpolation"] = json::list(methods);
    row["usable_begin_ns"] = integer(product.first.tai_ns);
    row["usable_end_ns"] = integer(product.last.tai_ns);
}

/// @brief Report the estimated minimum without claiming a unique or certified TCA.
/// @param inputs Normalized pair and time convention.
/// @param review Search result retaining gaps.
/// @param[in,out] row Machine-readable result.
/// @param[out] text Human-readable summary.
void separation(const Inputs& inputs, const Review& review, json::Object& row, std::ostream& text) {
    const auto& best = review.best;
    const auto tracks = inputs.ledger.tracks();
    text << tracks[0].object_id << " / " << tracks[1].object_id << '\n';
    const auto vector = [](const Vec3& v) {
        return json::list({number(v[0]), number(v[1]), number(v[2])});
    };
    row["tca_estimate_ns"] = best ? integer(best->tca.tai_ns) : "null";
    row["miss_m"] = best ? number(best->miss_m) : "null";
    row["relative_speed_mps"] = best ? number(best->speed_mps) : "null";
    row["relative_position_m"] = best ? vector(best->position) : "null";
    row["relative_velocity_mps"] = best ? vector(best->velocity) : "null";
    row["rtn_m"] = best && best->rtn_m ? vector(*best->rtn_m) : "null";
    if (!best) {
        text << "No usable interval for a closest approach.\n";
        return;
    }
    if (!inputs.relative) {
        if (const auto label = utc_label(best->tca)) row["tca_estimate_utc"] = q(*label);
    }
    text << "Estimated TCA on covered intervals " << timestamp(best->tca, inputs.relative)
         << "\nMiss " << best->miss_m << " m   relative speed " << best->speed_mps << " m/s\n";
    if (const auto& v = best->rtn_m)
        text << "Primary RTN [" << (*v)[0] << ", " << (*v)[1] << ", " << (*v)[2] << "] m\n";
}
} // namespace

int geometry(std::string_view command, std::span<const std::string> args) {
    const bool inspect = command == "inspect";
    if (args.size() == 1 && (args.front() == "--help" || args.front() == "-h")) {
        usage(inspect);
        return 0;
    }
    auto o = parse(inspect, args);
    std::optional<Product> product;
    if (inspect) product = read_product(o.objects[0], o.objects[0].ephemeris.stem().string());
    const auto inputs = product ? normalize_single(*product, o.max_gap, o.window)
                                : load_inputs(o.objects, o.max_gap, o.window);
    const auto& ledger = inputs.ledger;
    const auto grid = ledger.edges();
    const auto result = review(ledger);
    const bool complete = result.gaps.empty() && (inputs.full || !o.window.require_full);
    const auto axes = ledger.request().frame == ReferenceFrame::gcrf ? "GCRF" : "EME2000";
    const auto time = [&](Instant t) { return timestamp(t, inputs.relative); };
    json::Object row{{"schema", q(inspect ? "conjkit.inspect/v1" : "conjkit.closest/v1")},
                     {"version", q(CONJKIT_VERSION)},
                     {"ledger_sha256", q(digest::hex(ledger.identity()))},
                     {"frame", q(axes)},
                     {"time_basis", q(inputs.relative ? "elapsed" : "TAI_1970")},
                     {"begin_ns", integer(grid.front().tai_ns)},
                     {"end_ns", integer(grid.back().tai_ns)},
                     {"requested_start_ns",
                      inputs.requested_start ? integer(inputs.requested_start->tai_ns) : "null"},
                     {"requested_stop_ns",
                      inputs.requested_stop ? integer(inputs.requested_stop->tai_ns) : "null"},
                     {"max_gap_ns", integer(o.max_gap.count())},
                     {"intervals", std::to_string(grid.size() - 1)},
                     {"available_intervals", std::to_string(result.available)},
                     {"full_coverage", flag(inputs.full && result.gaps.empty())},
                     {"require_full_coverage", flag(o.window.require_full)},
                     {"complete", flag(complete)}};
    if (!inputs.relative) {
        if (auto start = utc_label(grid.front())) row["begin_utc"] = q(*start);
        if (auto stop = utc_label(grid.back())) row["end_utc"] = q(*stop);
    }
    json::List objects, gaps;
    for (const auto& track : ledger.tracks())
        objects.push_back(json::obj(
            {{"id", q(track.object_id)}, {"provenance_sha256", q(digest::hex(track.provenance))}}));
    row["objects"] = json::list(objects);

    std::ostringstream text;
    text << std::setprecision(10) << axes << "   " << (complete ? "complete" : "incomplete")
         << "   [" << time(grid.front()) << ", " << time(grid.back()) << "]\n";
    if (!inputs.full) text << "Requested interval clipped to usable coverage.\n";
    if (inspect)
        inspection(*product, ledger.tracks().front(), row, text);
    else
        separation(inputs, result, row, text);
    text << "Usable intervals " << result.available << '/' << grid.size() - 1 << '\n';
    for (const auto& g : result.gaps) {
        text << "  " << g.reason << " [" << time(g.begin) << ", " << time(g.end) << "]\n";
        gaps.push_back(json::obj({{"begin_ns", integer(g.begin.tai_ns)},
                                  {"end_ns", integer(g.end.tai_ns)},
                                  {"reason", q(g.reason)}}));
    }
    row["gaps"] = json::list(gaps);
    if (o.explain) {
        std::set<std::string_view> notes{
            inspect ? "Sample spacing uses original epochs. Covariance support is checked "
                      "independently."
                    : "The nominal minimum includes endpoints. A gap can hide a closer approach."};
        if (!inputs.full) notes.insert(advice("window"));
        for (const auto& g : result.gaps)
            notes.insert(advice(g.reason));
        json::List explanations;
        for (auto note : notes) {
            explanations.push_back(q(note));
            text << note << '\n';
        }
        row["explanations"] = json::list(explanations);
    }
    std::cout << (o.json ? json::obj(row) + "\n" : text.str());
    return complete ? 0 : 4;
}
} // namespace conjkit::case_io::pair
