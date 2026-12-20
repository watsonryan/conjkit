/**
 * @file trajectory.cpp
 * @brief Normalize a native track and covariance using only the trajectory component.
 * @author Watson
 */
#include <conjkit/trajectory.hpp>
#include <cmath>
#include <iostream>

/// @brief Cross the TAI epoch on a straight track with independent covariance knots.
/// @return Nonzero if either original support or the split position changes.
int main() {
    namespace tr = conjkit::trajectory;
    using namespace std::chrono_literals;
    tr::NativeProduct track;
    track.object_id = "A";
    auto& arc = track.segments.emplace_back();
    arc.frame = conjkit::ReferenceFrame::gcrf;
    arc.samples = {{{-1'000'000'000}, {{-3., 0., 0.}, {3., 0., 0.}}},
                   {{1'000'000'000}, {{3., 0., 0.}, {3., 0., 0.}}}};
    conjkit::Covariance6 cov{};
    for (unsigned i = 0; i < 6; ++i)
        cov[i][i] = i + 1.;
    arc.covariances = {{{-7}, arc.frame, cov}, {{7}, arc.frame, cov}};
    const std::array sources{tr::NativeSource{track, 1, 1}};
    const auto ledger = tr::normalize(sources, {{-7}, {7}, arc.frame, 2s, 2, {{0}}});
    if (!ledger || ledger->tracks().size() != 1 || ledger->edges().size() != 3) return 1;
    const auto& left = ledger->tracks()[0].arcs.at(0);
    std::cout << "Position at TAI epoch (m) = " << left.control_m[3][0] << '\n';
    return left.status != tr::Status::available ||
           left.covariance_status != tr::Status::available ||
           left.covariance.samples[1] != conjkit::CartesianCovariance{cov} ||
           left.state.samples[0].velocity_mps[0] != 3. ||
           std::abs(left.control_m[3][0]) > left.control_roundoff_m;
}
