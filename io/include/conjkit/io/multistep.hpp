/**
 * @file multistep.hpp
 * @brief Run the native orbital selection directly on a decoded Conjunction Data Message.
 * @author Watson
 */
#pragma once
#include <conjkit/io/transport.hpp>
#include <conjkit/multistep.hpp>

#include <variant>

namespace conjkit::multistep {
/// @brief Convert one object's instantaneous density sensitivity without assuming a shared driver.
/// @param object Source object with a complete response in RTN coordinates.
/// @param basis Requested output axes.
/// @return Position and velocity response, or an error for missing or invalid inputs.
[[nodiscard]] std::expected<uncertainty::StateDriver, Error>
density_driver(const io::CdmObject& object, encounter::Basis basis) noexcept;

/// @brief Read a pair of density responses from a CDM with both sets of metadata present.
/// @param message Source message with instantaneous RTN sensitivities in SI.
/// @param basis Retain RTN inputs for projection or request inertial components for inspection.
/// @return Responses with unit correlation and all stages enabled, or invalid input.
[[nodiscard]] std::expected<Density, Error>
density_from_cdm(const io::Cdm& message, encounter::Basis basis = encounter::Basis::rtn) noexcept;

/// @brief Run a common-epoch orbital study directly on a decoded CDM with both state covariances.
/// @details Builds a Study whose covariances stay in each object's RTN axes, so the result is
/// identical to calling run() on that study.
/// @param message Two inertial states, RTN covariances and a positive combined HBR in SI.
/// @param table UTC to TAI offsets covering the CDM TCA.
/// @param dependence Explicit independence or the full cross block in common inertial axes.
/// @param options Selection policy and numerical controls.
/// @return Stage evidence or failure before a coherent study could be formed.
[[nodiscard]] std::expected<Result, Error>
run(const io::Cdm& message, const io::OffsetTable& table,
    const std::variant<encounter::Independent, hall::Matrix6>& dependence,
    const Options& options = {});
} // namespace conjkit::multistep
