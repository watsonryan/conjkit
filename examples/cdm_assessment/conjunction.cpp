/**
 * @file conjunction.cpp
 * @brief Compare a synthetic provider alert with two planar estimates and a local review policy.
 * @author Watson
 */
#include <conjkit/analysis.hpp>
#include <conjkit/assessment.hpp>
#include <conjkit/screen.hpp>

#include <fstream>
#include <iostream>
#include <iterator>

using namespace conjkit;
using namespace std::chrono_literals;

/**
 * @brief Run a one-second linear screen around the supplied synthetic CDM's epoch.
 * @param argc Argument count including the executable name.
 * @param argv Executable name and path to examples/synthetic.cdm.
 * @return Zero for the expected example results or a nonzero diagnostic code.
 * @note Timing, scale, radius, coverage, delivery and threshold assumptions are fixture-specific.
 */
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream stream(argv[1], std::ios::binary);
    if (!stream) return 3;
    const std::string bytes{std::istreambuf_iterator<char>(stream), {}};
    const auto input = io::parse_cdm_kvn(bytes);
    if (!input || !input->pc_token || input->header.message_id != "SYNTHETIC-001") return 4;
    const auto profile = ReportingProfile::near_earth_v17(Service::basic, Source::hac);
    const analysis::Delivery delivery{{.primary = 1,
                                       .secondary = 2,
                                       .message_id = 42,
                                       .cdm_received = true,
                                       .can_received = true},
                                      ScreenEvidence{profile, Match::yes},
                                      Instant{1709078437000000000LL},
                                      37s,
                                      37s};
    const auto observed = analysis::observation(*input, delivery);
    if (!observed) return 5;
    const auto reporting_result = reporting::replay(*observed, profile);
    if (!reporting_result) return 6;

    const analysis::Model model{{1., 1.}, encounter::Independent{}, {1., 1.}, 30.};
    const auto local = analysis::estimate(*input, 37s, model);
    if (!local || !local->disk || !local->square) return 7;
    const auto& a = input->objects[0].state;
    const auto& b = input->objects[1].state;
    CartesianState start{};
    for (std::size_t i = 0; i < 3; ++i) {
        start.velocity_mps[i] = b.velocity_m_s[i] - a.velocity_m_s[i];
        start.position_m[i] = b.position_m[i] - a.position_m[i] - 0.5 * start.velocity_mps[i];
    }
    const auto pass = screen::linear(start, 1., screen::Sphere{1000.});
    if (!pass || pass->contact != screen::Contact::intersects) return 8;

    const auto point = Probability::binary64(local->disk->probability);
    if (!point) return 9;
    const assessment::Evidence evidence{.pc = *point,
                                        .observed_emergency = observed->observation.can_received};
    const auto review = assessment::evaluate(evidence, {1e-4}, *observed->observation.created_at);
    if (!review) return 10;
    std::cout.precision(12);
    std::cout << "Time from screen start (s)  " << pass->tca_s << "\nMiss distance (m)           "
              << pass->miss_m << "\nReported Pc                 " << *input->pc_token
              << "\nDisk estimate               " << local->disk->probability
              << "\nSquare estimate             " << local->square->probability
              << "\nObserved emergency          " << std::boolalpha << review->observed_emergency
              << "\nEmergency rule matched      "
              << (reporting_result->emergency.match == Match::yes)
              << "\nPlanning review requested   "
              << (review->priority == assessment::Priority::plan) << '\n';
    return !(pass->tca_s == 0.5 && pass->miss_m == 137 && local->disk->probability < 1e-4 &&
             local->square->probability > 1e-4 && reporting_result->emergency.match == Match::yes &&
             review->priority == assessment::Priority::plan);
}
