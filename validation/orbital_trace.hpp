/**
 * @file orbital_trace.hpp
 * @brief Validation-only, independent native executions for each pinned engine request.
 * @author Watson
 */
#pragma once

#include <conjkit/io/multistep.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string_view>

namespace conjkit::validation {
/// @brief Serialize three usage bits in accuracy, offset and duration order.
/// @param actual Calculated indicators.
/// @param cut Inclusive method cutoffs.
/// @return Three decimal digits with leading zeros suppressed.
inline int flags(const auto& actual, sequence::Indicators cut) {
    return 100 * (actual.inaccurate > cut.inaccurate) + 10 * (actual.offset > cut.offset) +
           (actual.extended > cut.extended);
}

/// @brief Write one optional quantity without replacing absence by zero.
/// @param value Available number or no estimate.
inline void field(const std::optional<double>& value) {
    if (value)
        std::cout << ' ' << *value;
    else
        std::cout << " -";
}

/// @brief Write one finite vector in component order.
/// @param values Cartesian vector or row of a matrix.
inline void vector(const auto& values) {
    for (double x : values)
        std::cout << ' ' << x;
}

/// @brief Write a single successful disk calculation, including the physical encounter basis.
/// @param g Compensated projection at linear closest approach.
/// @param p Disk estimate.
/// @param bits Optional physical applicability flags.
/// @param adjusted Whether the corresponding engine request adjusts positions along the normal.
inline void plane(const encounter::Prepared& g, const pc::Estimate& p, std::optional<double> bits,
                  bool adjusted) {
    std::cout << "stage plane " << (p.rounded_one ? "rounded_one" : "success") << " 10";
    field(bits);
    std::cout << " - " << p.probability << ' ' << p.probability << "\ngeometry "
              << (adjusted ? g.offset_s : 0.);
    vector(g.first_axis);
    vector(g.second_axis);
    vector(g.plane.mean_m);
    std::cout << ' ' << g.plane.xx_m2 << ' ' << g.plane.xy_m2 << ' ' << g.plane.yy_m2;
    vector(p.sigma_m);
    vector(p.absolute_mean_m);
    std::cout << '\n';
}

/// @brief Emit a failed request, a skipped stage or an evaluation with no result.
/// @param name Named analytical stage.
/// @param domain Error type or skip reason.
/// @param error Optional error discriminator within this type.
inline void absent(std::string_view name, std::string_view domain, int error = -1) {
    std::cout << "stage " << name << ' ' << domain;
    if (error >= 0) std::cout << '.' << error;
    std::cout << " - - - - -\n";
}

/// @brief Serialize an individual Hall attempt and the actual angular or temporal method.
/// @param name Reduction or integration.
/// @param stage Computation with its independent work and convergence details.
/// @param cut Stage-specific applicability limits.
/// @param history Emit every final time sample and every observed peak on a diagnostic rerun.
inline void count(std::string_view name, const multistep::Stage<hall::Result, hall::Error>& stage,
                  sequence::Indicators cut, bool history) {
    if (!stage) return absent(name, "idle");
    if (!*stage) return absent(name, "hall", static_cast<int>(stage->error()));
    const auto& v = **stage;
    using enum hall::Method;
    const int code = v.method == reduced         ? 20
                     : v.method == reduced_full  ? 25
                     : v.method == reduced_plane ? 26
                     : v.method == integrated    ? 30
                                                 : 35;
    std::cout << "stage " << name << " success " << code << ' ' << flags(v, cut) << ' '
              << v.evidence.nc << ' ' << v.evidence.pc_upper;
    field(v.evidence.pc);
    std::cout << "\nsearch " << v.peak_time_s << ' ' << v.sigma_time_s << ' ' << v.window.begin_s
              << ' ' << v.window.end_s << ' ' << v.segment.begin_s << ' ' << v.segment.end_s << ' '
              << v.samples.size() << ' ' << v.refinements << ' ' << v.refinement_delta;
    field(v.lebedev);
    field(v.refined);
    field(v.plane_alternative);
    std::cout << '\n';
    if (!history) return;
    for (const auto& p : v.peaks)
        std::cout << "peak " << p.time_s << ' ' << p.per_s << ' ' << p.left_s << ' ' << p.right_s
                  << ' ' << p.boundary << '\n';
    for (const auto& p : v.samples)
        std::cout << "rate " << p.time_s << ' ' << p.rate.per_s << ' ' << p.rate.underflow << '\n';
}

/// @brief Replay one named request with a fresh selector and retain its complete routing.
/// @param message Verified provider message.
/// @param table UTC offsets fixed before execution.
/// @param name Name of this individual invocation.
/// @param options Independent settings for this call.
/// @param history Write the sampled rate history for peak diagnosis only.
inline void execute(const io::Cdm& message, const io::OffsetTable& table, std::string_view name,
                    multistep::Options options, bool history = false) {
    std::cout << "call " << name << ' ' << options.density.has_value() << '\n';
    const auto run = multistep::run(message, table, encounter::Independent{}, options);
    if (!run) {
        std::cout << "error multistep." << static_cast<int>(run.error()) << '\n';
        return;
    }
    const auto& t = run->trace;
    if (!t.plane_attempted)
        absent("plane", "idle");
    else if (!run->geometry)
        absent("plane", "encounter", static_cast<int>(run->geometry.error()));
    else if (!run->plane)
        absent("plane", "missing");
    else if (!*run->plane)
        absent("plane", "pc", static_cast<int>(run->plane->error()));
    else {
        std::optional<double> bits;
        if (run->assessment) bits = flags(*run->assessment, options.plan.plane_cut);
        plane(*run->geometry, **run->plane, bits, true);
    }
    count("reduced", run->reduction, options.plan.reduction_cut, history);
    count("integrated", run->integral, options.plan.integral_cut, history);
    std::cout << "result " << static_cast<int>(t.adopted) << ' ' << t.review;
    field(t.pc);
    std::cout << ' ' << static_cast<int>(t.proxy_method);
    field(t.proxy);
    std::cout << ' ' << t.plane_attempted << t.reduction_attempted << t.integral_attempted
              << t.sample_attempted << '\n';
}

/// @brief Record the two separate comparison profiles and an optional high-resolution peak run.
/// @param message Verified EME2000 CDM with apparent velocities in inertial axes.
/// @param table Explicit validation epoch schedule.
/// @param profile One of plane, full or peak.
/// @return Zero on complete serialization or a nonzero input or stream status.
inline int trace(const io::Cdm& message, const io::OffsetTable& table, std::string_view profile) {
    const auto epoch = io::resolve(message.tca, table);
    if (!epoch || !message.hbr_m) return 4;
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10) << "decoded "
              << *message.header.message_id << ' ' << epoch->tai_ns << ' ' << *message.hbr_m
              << '\n';
    std::array<encounter::Object, 2> bodies{};
    for (unsigned i = 0; i < 2; ++i) {
        const auto& object = message.objects[i];
        const auto body = io::inertial_cartesian(object, *epoch);
        if (!body || !body->covariance || !object.covariance_si ||
            object.frame != io::Frame::eme2000)
            return 5;
        bodies[i] = {{object.state.position_m, object.state.velocity_m_s},
                     *epoch,
                     encounter::Frame::eme2000,
                     encounter::Basis::rtn,
                     {}};
        std::cout << "body " << i + 1;
        vector(object.state.position_m);
        vector(object.state.velocity_m_s);
        for (unsigned j = 0; j < 6; ++j) {
            for (unsigned k = 0; k <= j; ++k) {
                const auto value = (*object.covariance_si)[j][k];
                std::cout << ' ' << value;
                if (j < 3) bodies[i].covariance_m2[j][k] = bodies[i].covariance_m2[k][j] = value;
            }
        }
        for (const auto& row : *body->covariance)
            vector(row);
        uncertainty::StateDriver response{};
        if (object.density) {
            const auto converted = multistep::density_driver(object, encounter::Basis::inertial);
            if (!converted) return 5;
            response = *converted;
        }
        std::cout << ' ' << response.sigma;
        vector(response.sensitivity);
        std::cout << '\n';
    }
    multistep::Options base;
    base.orbit.probability = rates::Probability::single_entry;
    if (profile == "plane") {
        for (bool adjusted : {false, true}) {
            std::cout << "call " << (adjusted ? "adjustedPlane" : "rawPlane") << " 0\n";
            // Translation along relative velocity has zero projection. Do not reconstruct
            // rounded absolute positions to mimic the external adjusted calculation.
            auto g =
                encounter::prepare(bodies[0], bodies[1], encounter::Independent{}, base.limits);
            if (!g) {
                absent("plane", "encounter", static_cast<int>(g.error()));
                continue;
            }
            auto p = pc::disk(g->plane, {*message.hbr_m});
            if (!p) {
                absent("plane", "pc", static_cast<int>(p.error()));
                continue;
            }
            plane(*g, *p, {}, adjusted);
        }
    } else if (profile == "full") {
        auto corrected = base;
        if (message.objects[0].density && message.objects[1].density) {
            const auto density = multistep::density_from_cdm(message);
            if (!density) return 5;
            corrected.density = *density;
        }
        execute(message, table, "rawDefault", corrected);
        execute(message, table, "crossOff", base);
        // Forced comparisons include the zero-cross-block synthetic controls.
        base.velocity_check = multistep::VelocityCheck::diagonal;
        base.plan.reduction = base.plan.integral = sequence::Mode::force;
        execute(message, table, "forcedThree", base);
    } else if (profile == "peak") {
        base.velocity_check = multistep::VelocityCheck::diagonal;
        base.plan.reduction = sequence::Mode::force;
        base.plan.integral = sequence::Mode::prevent;
        execute(message, table, "reductionOnly", base);
        base.plan.integral = sequence::Mode::force;
        base.plan.full_window = true;
        execute(message, table, "extended", base, true);
        base.orbit.relative_tolerance = 1e-8;
        base.orbit.max_samples = 32769;
        execute(message, table, "finer", base, true);
    } else
        return 2;
    return !std::cout;
}
} // namespace conjkit::validation
