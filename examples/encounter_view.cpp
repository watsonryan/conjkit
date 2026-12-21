/**
 * @file encounter_view.cpp
 * @brief Export one automatic ground calculation and optional 3D rate history as JSON.
 * @author Watson
 */
#include <conjkit/io/multistep.hpp>
#include <conjkit/orbital_sampling.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <numbers>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>

namespace {
using namespace conjkit;

/// @brief Require an explicit dependence model and UTC offset, with an optional HBR override.
struct Request {
    std::optional<bool> shared;              ///< True for paired density sensitivities.
    std::optional<int> offset;               ///< TAI minus UTC at TCA in whole seconds.
    std::optional<std::size_t> rate_samples; ///< Optional extra integration sample budget.
    std::optional<double> radius;            ///< User-supplied combined radius in meters.
};

/// @brief Read one finite numeric argument, rejecting duplicates and trailing characters.
/// @param text Complete argument.
/// @param[out] field Destination with no previous value.
/// @return True for a complete number.
template <typename T> bool read_number(const char* text, std::optional<T>& field) {
    if (field) return false;
    std::istringstream input{text};
    T value{};
    if (!(input >> std::noskipws >> value) || !input.eof() || !std::isfinite(value)) return false;
    field = value;
    return true;
}

/// @brief Validate the complete command line before consuming the message.
/// @param argc Number of arguments.
/// @param argv Program and argument strings.
/// @return Explicit model settings or no value on any invalid combination.
std::optional<Request> parse(int argc, char** argv) {
    Request request{};
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg = argv[i];
        if (arg == "--independent" || arg == "--shared") {
            if (request.shared) return {};
            request.shared = arg == "--shared";
        } else if (arg == "--tai-minus-utc" && i + 1 < argc) {
            if (!read_number(argv[++i], request.offset)) return {};
        } else if (arg == "--rate-samples" && i + 1 < argc) {
            if (argv[i + 1][0] == '-' || !read_number(argv[++i], request.rate_samples) ||
                !*request.rate_samples || *request.rate_samples > 8193)
                return {};
        } else if (arg == "--radius-m" && i + 1 < argc) {
            if (!read_number(argv[++i], request.radius) || *request.radius <= 0.) return {};
        } else
            return {};
    }
    if (!request.shared || !request.offset || *request.offset < 10 || *request.offset > 99)
        return {};
    return request;
}

/// @brief Reject a nonfinite result before publishing the buffered document.
/// @param out JSON buffer.
/// @param value Optional scalar. Missing data is represented by null.
void number(std::ostream& out, std::optional<double> value) {
    if (!value)
        out << "null";
    else if (std::isfinite(*value))
        out << *value;
    else
        out.setstate(std::ios::failbit);
}

/// @brief Write numeric vectors in source order.
/// @param out JSON buffer.
/// @param values Cartesian state, in-plane coordinates or rate point.
void vector(std::ostream& out, const auto& values) {
    out << '[';
    bool first = true;
    for (double value : values) {
        if (!first) out << ',';
        first = false;
        number(out, value);
    }
    out << ']';
}

/// @brief List exceeded usage limits separately from the selector's overall verdict.
/// @param out JSON buffer.
/// @param actual Stage diagnostics or null when unavailable.
/// @param cut Usage limits for this stage.
void flags(std::ostream& out, const auto* actual, sequence::Indicators cut) {
    if (!actual) {
        out << "null";
        return;
    }
    out << '[';
    if (actual->extended > cut.extended) out << "\"duration\"";
    if (actual->offset > cut.offset) {
        if (actual->extended > cut.extended) out << ',';
        out << "\"offset\"";
    }
    if (actual->inaccurate > cut.inaccurate) {
        if (actual->extended > cut.extended || actual->offset > cut.offset) out << ',';
        out << "\"accuracy\"";
    }
    out << ']';
}

/// @brief Inner product of two inertial vectors.
/// @param a First vector.
/// @param b Second vector.
/// @return Signed projection when either vector is unit length.
double dot(const Vec3& a, const Vec3& b) {
    return std::fma(a[0], b[0], std::fma(a[1], b[1], a[2] * b[2]));
}

/// @brief Right-handed product of inertial vectors.
/// @param a First vector.
/// @param b Second vector.
/// @return Normal to the two supplied directions.
Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

/// @brief Normalize one of the primary directions validated by RTN covariance transport.
/// @param a Nonzero position or angular momentum.
/// @return Inertial unit vector.
Vec3 unit(const Vec3& a) {
    const auto length = std::hypot(a[0], a[1], a[2]);
    return {a[0] / length, a[1] / length, a[2] / length};
}

/// @brief Form a plot of the 50 and 95 percent joint contours in physical meters.
/// @param out JSON destination for center and two maps from the unit circle.
/// @param g Valid projection onto the encounter plane.
/// @param radial Unit radial direction at reported TCA.
/// @param normal Unit angular momentum direction at reported TCA.
void contours(std::ostream& out, const encounter::Prepared& g, const Vec3& radial,
              const Vec3& normal) {
    const auto& p = g.plane;
    auto x = dot(g.first_axis, radial), y = dot(g.second_axis, radial);
    const bool polar = std::hypot(x, y) < .15;
    if (polar) {
        x = dot(g.first_axis, normal);
        y = dot(g.second_axis, normal);
    }
    const double length = std::hypot(x, y);
    x /= length;
    y /= length;
    const auto rotate = [&](double a, double b) {
        return std::array{std::fma(y, a, -x * b), std::fma(x, a, y * b)};
    };
    out << "{\"vertical\":\"" << (polar ? "normal" : "radial") << "\",\"mean_m\":";
    vector(out, rotate(p.mean_m[0], p.mean_m[1]));
    // Factor before rotating so the minor variance survives a change of display axes.
    const double l00 = std::sqrt(p.xx_m2), l10 = p.xy_m2 / l00;
    const double l11 = std::sqrt(std::fma(-l10, l10, p.yy_m2));
    const auto a = rotate(l00, l10), b = rotate(0., l11);
    for (int percent : {50, 95}) {
        const auto scale = std::sqrt(-2. * std::log1p(-percent / 100.));
        out << ",\"contour" << percent << "_m\":[";
        vector(out, std::array{scale * a[0], scale * b[0]});
        out << ',';
        vector(out, std::array{scale * a[1], scale * b[1]});
        out << ']';
    }
    out << '}';
}

/// @brief Sample the nominal two-body orbits on an evenly spaced grid centered on reported TCA.
/// @param out JSON buffer, marked invalid if either orbit cannot be propagated.
/// @param message Input inertial states at the common epoch.
/// @param geometry Rectilinear geometry used only to size the display window.
/// @param integral Optional rate history whose peak may require a wider view.
void track(std::ostream& out, const io::Cdm& message, const encounter::Prepared& geometry,
           const hall::Result* integral) {
    const double span =
        std::min(3600., std::max({.001, 2.5 * geometry.miss_m / geometry.speed_mps,
                                  integral ? 1.2 * std::abs(integral->peak_time_s) : 0.}));
    const auto& a = message.objects[0].state;
    const auto& b = message.objects[1].state;
    const double mu = hall::Encounter{}.mu_m3_s2;
    const auto radial = unit(a.position_m);
    const auto normal = unit(cross(radial, a.velocity_m_s));
    const auto transverse = cross(normal, radial);
    std::array<std::array<double, 4>, 321> track_rtn{};
    std::array<double, 321> distances{};
    out << '[';
    for (int i = -160; i <= 160; ++i) {
        const double t = span * (i / 160.);
        const auto primary = orbital_sampling::propagate({a.position_m, a.velocity_m_s}, mu, t);
        const auto secondary = orbital_sampling::propagate({b.position_m, b.velocity_m_s}, mu, t);
        if (!primary || !secondary) {
            out.setstate(std::ios::failbit);
            return;
        }
        if (i != -160) out << ',';
        const auto& p = primary->position_m;
        const auto& s = secondary->position_m;
        const Vec3 relative{s[0] - p[0], s[1] - p[1], s[2] - p[2]};
        vector(out, std::array{t, relative[0], relative[1], relative[2]});
        track_rtn[i + 160] = {t, dot(radial, relative), dot(transverse, relative),
                              dot(normal, relative)};
        distances[i + 160] = std::hypot(relative[0], relative[1], relative[2]);
    }
    out << "],\"distance_m\":";
    vector(out, distances);
    out << ",\"track_rtn_m\":[";
    for (std::size_t i = 0; i < track_rtn.size(); ++i) {
        if (i) out << ',';
        vector(out, track_rtn[i]);
    }
    out << "],\"display\":";
    contours(out, geometry, radial, normal);
}

/// @brief Preserve the native execution order, attempted stages and produced scopes.
/// @param out JSON destination.
/// @param t Completed selection, unaffected by separate diagnostics.
void attempts(std::ostream& out, const sequence::Trace& t) {
    const auto stage = [&](sequence::Stage id, bool requested, sequence::State state,
                           const sequence::EvaluatedDomain* actual) {
        if (id != sequence::Stage::plane) out << ',';
        out << "{\"stage\":" << int(id) << ",\"attempted\":" << requested
            << ",\"state\":" << int(state) << ",\"actual\":";
        if (!actual) {
            out << "null}";
            return;
        }
        const auto& s = actual->scope;
        out << "{\"method\":" << int(s.method) << ",\"provider\":" << int(s.identity.provider)
            << ",\"predicate\":" << int(s.predicate) << ",\"quantity\":" << int(s.quantity)
            << ",\"support\":" << int(s.support) << ",\"origin_ns\":";
        if (s.origin)
            out << '"' << s.origin->tai_ns << '"';
        else
            out << "null";
        out << ",\"offset_s\":";
        number(out, s.offset_s);
        out << ",\"pieces_s\":[";
        for (std::size_t i = 0; i < s.pieces.size(); ++i) {
            if (i) out << ',';
            vector(out, std::array{s.pieces[i].begin_s, s.pieces[i].end_s});
        }
        out << "]}}";
    };
    const auto actual = [](const auto& value) {
        return value && value->domain ? &*value->domain : nullptr;
    };
    out << std::boolalpha << '[';
    stage(sequence::Stage::plane, t.plane_attempted, t.plane_state,
          t.plane_domain ? &*t.plane_domain : nullptr);
    stage(sequence::Stage::reduction, t.reduction_attempted, t.reduction_state,
          actual(t.reduction));
    stage(sequence::Stage::integral, t.integral_attempted, t.integral_state, actual(t.integral));
    stage(sequence::Stage::sample, t.sample_attempted, t.sample_state, actual(t.sample));
    out << ']';
}

/// @brief Export quadrature work even when a complete time history is unavailable.
/// @param out JSON destination.
/// @param origin Exact TAI origin of all offsets.
/// @param work Search and integration limits, physical samples and angular work.
void rate_work(std::ostream& out, Instant origin,
               const std::optional<hall::IntegrationWork>& work) {
    if (!work) {
        out << "null";
        return;
    }
    const auto window = [&](const auto& limits) {
        if (limits)
            vector(out, std::array{limits->begin_s, limits->end_s});
        else
            out << "null";
    };
    const auto& cost = work->work;
    out << "{\"origin_ns\":\"" << origin.tai_ns << "\",\"search_s\":";
    window(work->domain);
    out << ",\"window_s\":";
    window(work->window);
    out << ",\"samples\":" << cost.samples << ",\"nodes\":" << cost.nodes
        << ",\"underflow\":" << cost.underflow << ",\"refinements\":" << cost.refinements
        << ",\"angular_delta\":";
    number(out, cost.angular_delta);
    out << ",\"time_delta\":";
    number(out, cost.time_delta);
    out << '}';
}

/// @brief Serialize the selector evidence and the independent time series in SI units.
/// @param out JSON buffer. Keys and enumerated strings are fixed literals.
/// @param message Decoded input with the effective combined radius.
/// @param options Settings shared by both calculations.
/// @param automatic Unmodified selector result with a valid projection.
/// @param epoch Exact TAI origin of the propagated inputs.
void write(std::ostream& out, const io::Cdm& message, const multistep::Options& options,
           const multistep::Result& automatic, Instant epoch) {
    const auto& t = automatic.trace;
    const auto requested = options.diagnostic_samples;
    const auto& stage = t.integral_attempted ? automatic.integral : automatic.diagnostic;
    const auto& g = *automatic.geometry;
    const auto& p = g.plane;
    const bool forced = requested && !t.integral_attempted;
    const auto* integral = stage && *stage ? &**stage : nullptr;
    out << std::boolalpha << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "{\"status\":\"" << (t.pc ? "present" : "unavailable")
        << "\",\"method\":" << static_cast<int>(t.adopted) << ",\"pc\":";
    number(out, t.pc);
    out << ",\"review\":" << t.review << ",\"applicability_review\":" << t.applicability_review
        << ",\"selector_revision\":\"" << sequence::revision
        << "\",\"reasons\":" << sequence::encode_reasons(t.reasons)
        << ",\"shared\":" << options.density.has_value() << ",\"single_entry\":true"
        << ",\"rate_source\":\""
        << (forced                 ? "diagnostic"
            : t.integral_attempted ? "selected_work"
                                   : "none")
        << "\",\"rate_budget\":"
        << (forced                 ? *requested
            : t.integral_attempted ? options.orbit.max_samples
                                   : 0)
        << ",\"forced\":" << forced << ",\"attempts\":";
    attempts(out, t);
    out << ",\"rate_status\":\""
        << (integral                         ? "present"
            : forced || t.integral_attempted ? "failed"
                                             : "disabled")
        << "\",\"rate_work\":";
    rate_work(out, epoch, forced ? automatic.diagnostic_work : automatic.integral_work);
    out << ",\"plane_pc\":";
    number(out, t.first);
    std::optional<double> major, minor, area;
    if (automatic.plane && *automatic.plane) {
        const auto sigma = (**automatic.plane).sigma_m;
        // Diagonal entries already are eigenvalues. Avoid a second rounding in their ratio.
        major = p.xy_m2 == 0. ? std::sqrt(std::max(p.xx_m2, p.yy_m2)) : sigma[0];
        minor = p.xy_m2 == 0. ? std::sqrt(std::min(p.xx_m2, p.yy_m2)) : sigma[1];
        const auto joint = *major * *minor * (2. * std::numbers::pi * std::log(20.));
        if (std::isfinite(joint) && joint > 0.) area = joint;
    }
    out << ",\"sigma_major_m\":";
    number(out, major);
    out << ",\"sigma_minor_m\":";
    number(out, minor);
    out << ",\"area95_m2\":";
    number(out, area);
    out << ",\"plane_flags\":";
    flags(out, automatic.assessment ? &*automatic.assessment : nullptr, options.plan.plane_cut);
    out << ",\"reduction_flags\":";
    flags(out, t.reduction ? &t.reduction->usage : nullptr, options.plan.reduction_cut);
    out << ",\"integral_flags\":";
    flags(out, integral, options.plan.integral_cut);
    out << ",\"miss_m\":";
    number(out, g.miss_m);
    out << ",\"offset_s\":";
    number(out, g.offset_s);
    out << ",\"speed_mps\":";
    number(out, g.speed_mps);
    out << ",\"radius_m\":";
    number(out, message.hbr_m);
    out << ",\"mean_m\":";
    vector(out, p.mean_m);
    out << ",\"cov_m2\":[";
    vector(out, std::array{p.xx_m2, p.xy_m2});
    out << ',';
    vector(out, std::array{p.xy_m2, p.yy_m2});
    out << "],\"axes\":[";
    vector(out, g.first_axis);
    out << ',';
    vector(out, g.second_axis);
    out << "],\"state\":[";
    for (unsigned i = 0; i < 2; ++i) {
        if (i) out << ',';
        const auto& r = message.objects[i].state.position_m;
        const auto& v = message.objects[i].state.velocity_m_s;
        vector(out, std::array{r[0], r[1], r[2], v[0], v[1], v[2]});
    }
    out << "],\"integral_error\":";
    if (stage && !*stage)
        out << static_cast<int>(stage->error());
    else
        out << "null";
    out << ",\"nc\":";
    number(out, integral ? std::optional{integral->evidence.nc} : std::nullopt);
    out << ",\"peak_s\":";
    number(out, integral ? std::optional{integral->peak_time_s} : std::nullopt);
    out << ",\"rates\":[";
    if (integral)
        for (std::size_t i = 0; i < integral->samples.size(); ++i) {
            if (i) out << ',';
            const auto& row = integral->samples[i];
            vector(out, std::array{row.time_s, row.rate.per_s});
        }
    out << "],\"underflow\":[";
    if (integral)
        for (std::size_t i = 0; i < integral->samples.size(); ++i) {
            if (i) out << ',';
            out << integral->samples[i].rate.underflow;
        }
    out << "],\"track\":";
    track(out, message, g, forced ? nullptr : integral);
    out << "}\n";
}

/// @brief Identify the unavailable measurement while preserving the validated message.
/// @param error Encounter-plane preparation error.
/// @return Stable diagnostic label.
std::string_view reason(encounter::Error error) {
    using enum encounter::Error;
    switch (error) {
    case invalid_limits:
        return "invalid_limits";
    case invalid_state:
        return "invalid_state";
    case frame_mismatch:
        return "frame_mismatch";
    case epoch_mismatch:
        return "epoch_mismatch";
    case undefined_rtn:
        return "undefined_rtn";
    case bad_covariance:
        return "bad_covariance";
    case bad_joint_covariance:
        return "bad_joint_covariance";
    case slow_encounter:
        return "slow_encounter";
    case outside_window:
        return "outside_window";
    case numerical_range:
        return "numerical_range";
    case missing_dependence:
        return "missing_dependence";
    }
    return "unknown_geometry";
}

/// @brief Emit a diagnostic on the error stream, leaving stdout free of partial JSON.
/// @param message Reason the snapshot is unavailable.
/// @return Nonzero process status.
int fail(std::string_view message) {
    std::cerr << message << '\n';
    return 1;
}
} // namespace

/// @brief Evaluate a CDM and publish one machine-readable snapshot.
/// @details Run encounter_view --independent --tai-minus-utc 37 --radius-m 30
/// with examples/synthetic.cdm on standard input. Use --shared only for paired
/// density sensitivities. The UTC offset applies only at the reported TCA.
/// The example uses unscaled CDM covariances and the single-entry assumption
/// for Hall probabilities. An optional --rate-samples N request cannot change the
/// selected method, probability or review status. Rates are expected inward
/// crossings per second, with times relative to the reported TCA. Each track
/// point gives elapsed seconds and the nominal inertial displacement of the
/// secondary from the primary in meters.
/// @param argc Argument count.
/// @param argv Model, UTC offset at TCA and optional hard-body radius in meters.
/// @return Zero for complete evidence, four when local results are unavailable, one for invalid
/// input.
int main(int argc, char** argv) {
    using namespace std::chrono;
    const auto request = parse(argc, argv);
    if (!request)
        return fail("Usage: encounter_view (--independent | --shared) --tai-minus-utc SECONDS "
                    "[--radius-m M] [--rate-samples 1..8193]");
    const std::string bytes{std::istreambuf_iterator<char>(std::cin), {}};
    auto message = io::parse_provider_cdm_kvn(bytes);
    if (!message) return fail(message.error().reason);
    if (request->radius) message->hbr_m = request->radius;
    if (!message->hbr_m) return fail("Missing combined HBR. Supply --radius-m in meters.");
    const auto date = message->tca.date;
    const std::array offsets{io::Offset{date, seconds{*request->offset}}};
    const io::OffsetTable table{offsets, year_month_day{sys_days{date} + days{1}}};
    multistep::Options options;
    options.orbit.probability = rates::Probability::single_entry;
    options.diagnostic_samples = request->rate_samples;
    if (*request->shared) {
        const auto density = multistep::density_from_cdm(*message);
        if (!density) return fail("Shared errors require both valid density responses.");
        options.density = *density;
    }
    const auto automatic = multistep::run(*message, table, encounter::Independent{}, options);
    if (!automatic && automatic.error() != multistep::Error::covariance &&
        automatic.error() != multistep::Error::invalid_result)
        return fail("Invalid encounter, time or dependence model.");
    std::ostringstream json;
    if (!automatic || !automatic->geometry) {
        const auto failure = automatic ? reason(automatic->geometry.error())
                             : automatic.error() == multistep::Error::covariance ? "covariance"
                                                                                 : "invalid_result";
        json << std::setprecision(std::numeric_limits<double>::max_digits10)
             << "{\"status\":\"unavailable\",\"pc\":null,\"review\":true,\"applicability_review\":"
                "true,"
                "\"selector_revision\":\""
             << sequence::revision << "\",\"reasons\":"
             << (automatic ? sequence::encode_reasons(automatic->trace.reasons) : "[]")
             << ",\"attempts\":";
        if (automatic)
            attempts(json, automatic->trace);
        else
            json << "[]";
        json << ",\"reason\":\"" << failure << "\",\"radius_m\":";
        number(json, message->hbr_m);
        json << "}\n";
        if (!json) return fail("Invalid numerical output.");
        std::cout << json.str();
        return std::cout ? 4 : 1;
    }
    // The successful CDM adapter already validated this exact UTC-to-TAI conversion.
    write(json, *message, options, *automatic, *io::resolve(message->tca, table));
    if (!json) return fail("Invalid numerical output.");
    std::cout << json.str();
    return !std::cout;
}
