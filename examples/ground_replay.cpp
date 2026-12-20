/**
 * @file ground_replay.cpp
 * @brief Exercise a complete protected-vehicle replay through the installed host library.
 * @author Watson
 */
#include "ground_cases.hpp"
#include <fstream>
#include <iostream>
#include <iterator>

/// @brief Apply a fixed, independent expectation to each raw input variation.
/// @param argc Program name and path to the synthetic CDM.
/// @param argv First argument names the example CDM.
/// @return Zero only if all cases have the expected disposition.
int main(int argc, char** argv) {
    using namespace ground_cases;
    using enum assessment::Priority;
    if (argc != 2) return 2;
    std::ifstream file(argv[1], std::ios::binary);
    const std::string bytes{std::istreambuf_iterator<char>(file), {}};
    if (bytes.empty()) return 3;
    /// @brief Expected outcome declared independently of program results.
    struct Expected {
        const char* name;              ///< Human-readable case identifier.
        Case setup;                    ///< Archive, workflow and propagation controls.
        assessment::Priority priority; ///< Expected planning category.
        bool ready; ///< Whether a complete independent review package is expected.
    };
    const std::array cases{
        Expected{"low", {}, monitor, true},
        Expected{"high", {.high = true}, plan, true},
        Expected{"ambiguous", {.ambiguous = true}, review, false},
        Expected{"notification", {.emergency = true}, plan, true},
        Expected{
            "correction", {.corrected = true, .duplicate = true, .reorder = true}, monitor, true},
        Expected{"secondary risk", {.adverse = true}, monitor, false},
        Expected{"cutoff change", {.stale = true}, review, false},
        Expected{"retry", {.retry = true}, monitor, true},
        Expected{"missing bound", {.missing = true}, monitor, false},
        Expected{"alternate partition",
                 {.refine = true, .shift = 1, .translate = 100000, .width = 2},
                 monitor,
                 true}};
    for (const auto& test : cases) {
        auto result = ground_cases::run(bytes, test.setup);
        if (!result) return 4;
        const auto& r = *result;
        std::cout << test.name << "  event " << r.observation.event.id << "  TAI ns ["
                  << r.observation.event.time.earliest().tai_ns << ", "
                  << r.observation.event.time.latest().tai_ns << "]  method "
                  << int(r.calculation.trace.adopted) << "  priority "
                  << (r.assessment.priority == monitor ? "monitor"
                      : r.assessment.priority == plan  ? "plan"
                                                       : "review")
                  << "  pair-slabs " << r.campaign.nominal.coverage.total << "  unassessed "
                  << r.unassessed << "  ready for independent review " << std::boolalpha
                  << r.ready_for_review() << "  manifest " << digest::hex(r.campaign.manifest)
                  << '\n';
        if (r.assessment.priority != test.priority || r.ready_for_review() != test.ready ||
            r.observation.event.id != 501 || r.calculation.trace.adopted != sequence::Code::plane ||
            r.audit.expected != 1 || r.audit.matched != 1 || r.audit.worst_endpoint_ns > 2000 ||
            r.local.scope.run != r.campaign.manifest || r.campaign.scenarios.size() != 3 ||
            r.campaign.nominal.coverage.total != (test.setup.refine ? 8u : 4u))
            return 5;
    }
    for (auto failure : {Case{.absent = true}, Case{.reconstructed = true}}) {
        auto stop = ground_cases::run(bytes, failure);
        if (stop || stop.error() != ground::Error::screening) return 6;
    }
    return 0;
}
