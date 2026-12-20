/**
 * @file record.hpp
 * @brief Decode the common-epoch encounter record shared by the validation executables.
 * @author Watson
 */
#pragma once
#include <conjkit/encounter.hpp>
#include <istream>

/// @brief Offline SI validation protocol.
namespace conjkit::validation {
/**
 * @brief Decode one state and its lower-triangular RTN position covariance.
 * @param input Whitespace-separated SI values from the validation decoder.
 * @return Body at the shared nominal epoch, with the time origin set to zero.
 */
inline encounter::Object body(std::istream& input) {
    encounter::Object object{};
    object.frame = encounter::Frame::eme2000;
    object.basis = encounter::Basis::rtn;
    for (auto& x : object.state.position_m)
        input >> x;
    for (auto& v : object.state.velocity_mps)
        input >> v;
    auto& c = object.covariance_m2;
    for (unsigned i = 0; i < 3; ++i) {
        for (unsigned j = 0; j <= i; ++j) {
            input >> c[i][j];
            c[j][i] = c[i][j];
        }
    }
    return object;
}

} // namespace conjkit::validation
