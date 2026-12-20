/**
 * @file orbital.cpp
 * @brief Replay orbital stages on one verified provider message read from standard input.
 * @author Watson
 */
#include "orbital_trace.hpp"
#include <charconv>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <string>

namespace {
using namespace conjkit;

using validation::flags;

/// @brief Emit a capped estimate, violation flags, raw count and integration effort.
/// @param stage Result from one attempted Hall calculation.
/// @param cut Applicability cutoffs.
void emit(const multistep::Stage<hall::Result, hall::Error>& stage, sequence::Indicators cut) {
    if (!stage || !*stage) {
        std::cout << " - - - " << (stage ? -1 - static_cast<int>(stage->error()) : -100);
        return;
    }
    const auto& v = **stage;
    std::cout << ' ' << v.evidence.pc_upper << ' ' << flags(v, cut) << ' ' << v.evidence.nc << ' '
              << v.samples.size();
}
} // namespace

/// @brief Run automatic adoption and a separate forced comparison on the identical CDM.
/// @param argc Three arguments for a study or four for an aggregate.
/// @param argv Trial count and stream key, or --limits and counts, or --trace and profile.
/// @return Nonzero on an invalid request, message, study or output error.
int main(int argc, char** argv) {
    using namespace std::chrono;
    const bool limits = argc == 4 && std::string_view(argv[1]) == "--limits";
    const bool tracing = argc == 3 && std::string_view(argv[1]) == "--trace";
    if (argc != 3 && !limits) return 2;
    std::array<std::uint64_t, 2> args{};
    for (int i = 0; !tracing && i < 2; ++i) {
        const std::string_view token = argv[i + 1 + limits];
        const auto [end, error] =
            std::from_chars(token.data(), token.data() + token.size(), args[i]);
        if (error != std::errc{} || end != token.data() + token.size()) return 2;
    }
    if (limits) {
        const auto bounds = sdmc::limits({args[1], args[0]}, .9999);
        if (!bounds) return 2;
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << bounds->central.lower << ' ' << bounds->central.upper << '\n';
        return !std::cout;
    }
    constexpr std::array offsets{io::Offset{2020y / January / 1, 37s}};
    const io::OffsetTable table{offsets, 2025y / January / 1};
    const std::string bytes{std::istreambuf_iterator<char>{std::cin}, {}};
    const auto message = io::parse_provider_cdm_kvn(bytes);
    if (!message || !message->header.message_id) return 3;
    if (tracing) return validation::trace(*message, table, argv[2]);
    multistep::Options options;
    options.orbit.probability = rates::Probability::single_entry;
    const auto natural = multistep::run(*message, table, encounter::Independent{}, options);
    if (!natural) return 10 + static_cast<int>(natural.error());
    // Keep the default route above. The forced comparison also covers fixtures with
    // independently specified position and velocity errors and positive velocity variances.
    options.velocity_check = multistep::VelocityCheck::diagonal;
    options.plan.integral = sequence::Mode::force;
    if (args[0]) {
        options.plan.sample = sequence::Mode::force;
        multistep::Trials t;
        t.seed = args[1];
        t.trials = args[0];
        t.confidence = .9999;
        options.sampling = t;
    }
    const auto r = multistep::run(*message, table, encounter::Independent{}, options);
    if (!r) return 20 + static_cast<int>(r.error());
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
              << *message->header.message_id << ' ' << static_cast<int>(natural->trace.adopted)
              << ' ' << natural->trace.review << ' ';
    if (natural->trace.pc)
        std::cout << *natural->trace.pc;
    else
        std::cout << '-';
    std::cout << ' ';
    if (r->trace.first)
        std::cout << *r->trace.first;
    else
        std::cout << '-';
    std::cout << ' ';
    if (r->assessment)
        std::cout << flags(*r->assessment, options.plan.plane_cut);
    else
        std::cout << '-';
    emit(r->reduction, options.plan.reduction_cut);
    emit(r->integral, options.plan.integral_cut);
    if (args[0]) {
        if (r->sample && *r->sample) {
            if (!r->sampled_elements) return 32;
            const auto& v = **r->sample;
            std::cout << ' ' << v.counts.hits << ' ' << v.counts.trials << ' ' << v.central.lower
                      << ' ' << v.central.upper << ' ' << v.meets_target << ' '
                      << r->sample_window->begin_s << ' ' << r->sample_window->end_s;
        } else {
            if (!r->sample) return 30;
            const auto f = r->sample->error();
            std::visit([](auto e) { std::cerr << static_cast<int>(e); }, f.cause);
            if (f.trial) std::cerr << " trial " << *f.trial;
            return 31;
        }
    }
    const auto& trace = natural->trace;
    std::cout << " attempted=" << trace.plane_attempted << trace.reduction_attempted
              << trace.integral_attempted << trace.sample_attempted << '\n';
    return !std::cout;
}
