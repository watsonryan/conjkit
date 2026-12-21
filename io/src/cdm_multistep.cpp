/**
 * @file cdm_multistep.cpp
 * @brief Bind decoded message fields to the native orbital selection.
 * @author Watson
 */
#include <conjkit/io/multistep.hpp>

#include <cmath>

namespace conjkit::multistep {
namespace {
/// @brief Require three finite components before using a provider response.
/// @param v Position or velocity sensitivity.
/// @return True for finite components.
bool finite(const std::array<double, 3>& v) noexcept {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}
} // namespace

std::expected<uncertainty::StateDriver, Error> density_driver(const io::CdmObject& object,
                                                              encounter::Basis basis) noexcept {
    if (basis != encounter::Basis::rtn && basis != encounter::Basis::inertial)
        return std::unexpected(Error::invalid_options);
    if (!object.density || (object.frame != io::Frame::gcrf && object.frame != io::Frame::eme2000))
        return std::unexpected(Error::invalid_study);
    const auto& d = *object.density;
    if (!(d.uncertainty >= 0.) || !std::isfinite(d.uncertainty) || !finite(d.position_m) ||
        !finite(d.velocity_m_s))
        return std::unexpected(Error::invalid_study);
    uncertainty::StateDriver driver{};
    driver.sigma = d.uncertainty;
    for (unsigned j = 0; j < 3; ++j) {
        driver.sensitivity[j] = d.position_m[j];
        driver.sensitivity[j + 3] = d.velocity_m_s[j];
    }
    if (basis == encounter::Basis::inertial)
        return inertial_driver({object.state.position_m, object.state.velocity_m_s}, driver);
    return driver;
}

std::expected<Density, Error> density_from_cdm(const io::Cdm& message,
                                               encounter::Basis basis) noexcept {
    if (message.objects[0].frame != message.objects[1].frame)
        return std::unexpected(Error::invalid_study);
    const auto first = density_driver(message.objects[0], basis);
    const auto second = density_driver(message.objects[1], basis);
    if (!first || !second) return std::unexpected(!first ? first.error() : second.error());
    Density result{*first, *second};
    result.basis = basis;
    return result;
}

/// @brief Bind a decoded message to a study that keeps each covariance in its RTN axes.
std::expected<Result, Error>
run(const io::Cdm& message, const io::OffsetTable& table,
    const std::variant<encounter::Independent, hall::Matrix6>& dependence, const Options& options) {
    const auto epoch = io::resolve(message.tca, table);
    if (!epoch || !message.hbr_m) return std::unexpected(Error::invalid_study);
    const auto& [a, b] = message.objects;
    if ((a.frame != io::Frame::eme2000 && a.frame != io::Frame::gcrf) || a.frame != b.frame ||
        !a.covariance_si || !b.covariance_si)
        return std::unexpected(Error::invalid_study);
    Study s{};
    s.epoch = *epoch;
    s.frame = a.frame == io::Frame::eme2000 ? encounter::Frame::eme2000 : encounter::Frame::gcrf;
    s.covariance_basis = encounter::Basis::rtn;
    auto& e = s.encounter;
    e.primary = {a.state.position_m, a.state.velocity_m_s};
    e.secondary = {b.state.position_m, b.state.velocity_m_s};
    e.primary_covariance = *a.covariance_si;
    e.secondary_covariance = *b.covariance_si;
    if (const auto* x = std::get_if<hall::Matrix6>(&dependence)) e.cross_covariance = *x;
    e.radius_m = *message.hbr_m;
    return run(s, options);
}
} // namespace conjkit::multistep
