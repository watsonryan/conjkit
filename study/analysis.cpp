/**
 * @file analysis.cpp
 * @brief Convert source records to reporting evidence and short-encounter inputs independently.
 * @author Watson
 */
#include <conjkit/analysis.hpp>
#include <conjkit/errors.hpp>
#include <cmath>

namespace conjkit::analysis {
Result<ProviderEvent> observation(const io::Cdm& cdm, const Delivery& delivery) noexcept {
    auto record = delivery.record;
    const auto created = cdm.header.creation_date.to_tai(delivery.creation_offset);
    const auto tca = cdm.tca.to_tai(delivery.tca_offset);
    if (!created || !tca || (record.created_at && *record.created_at != *created))
        return std::unexpected(Fault::bad_time);
    if (!record.primary || !record.secondary || record.secondary == record.primary ||
        !record.message_id)
        return std::unexpected(Fault::bad_identity);
    record.created_at = *created;
    return ProviderEvent{record,   delivery.screen, delivery.screened_at, TcaWindow::point(*tca),
                         cdm.miss, cdm.pc};
}

std::expected<Estimates, Failure> estimate(const io::Cdm& cdm, std::chrono::seconds tca_offset,
                                           const Model& model) noexcept {
    const auto tca = cdm.tca.to_tai(tca_offset);
    if (!tca) return std::unexpected(Error::bad_epoch);
    const double radius = model.combined_radius_m;
    if (!(radius > 0) || !std::isfinite(radius)) return std::unexpected(Error::invalid_radius);

    std::array<encounter::Object, 2> bodies{};
    std::array<AppliedScale, 2> scaling{};
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        const auto& source = cdm.objects[i];
        const auto convention = model.scaling[i];
        double input = model.covariance_factors[i];
        if (convention != Scale::supplied_covariance) {
            if ((convention != Scale::provider_covariance && convention != Scale::provider_sigma) ||
                input != 1. || !source.covariance_scale)
                return std::unexpected(Error::invalid_scale);
            input = *source.covariance_scale;
        }
        if (!(input > 0.) || !std::isfinite(input)) return std::unexpected(Error::invalid_scale);
        const double scale = convention == Scale::provider_sigma ? input * input : input;
        if (!(scale > 0.) || !std::isfinite(scale)) return std::unexpected(Error::invalid_scale);
        scaling[i] = {convention, input, scale};
        if (!source.covariance_si) return std::unexpected(Error::missing_covariance);
        auto& body = bodies[i];
        switch (source.frame) {
        case io::Frame::eme2000:
            body.frame = encounter::Frame::eme2000;
            break;
        case io::Frame::gcrf:
            body.frame = encounter::Frame::gcrf;
            break;
        default:
            return std::unexpected(Error::unsupported_frame);
        }
        body.state = {source.state.position_m, source.state.velocity_m_s};
        body.epoch = *tca;
        body.basis = encounter::Basis::rtn;
        for (std::size_t j = 0; j < 3; ++j) {
            for (std::size_t k = 0; k < 3; ++k) {
                const double original = (*source.covariance_si)[j][k];
                if (!std::isfinite(original))
                    return std::unexpected(encounter::Error::bad_covariance);
                const double scaled = original * scale;
                if (!std::isfinite(scaled) || (original != 0 && scaled == 0))
                    return std::unexpected(encounter::Error::numerical_range);
                body.covariance_m2[j][k] = scaled;
            }
        }
    }
    auto e = encounter::prepare(bodies[0], bodies[1], model.dependence, model.limits);
    if (!e) return error_of(e);
    return Estimates{*e, pc::disk(e->plane, HardBodyRadius{radius}),
                     pc::principal_square(e->plane, HardBodyRadius{radius}), scaling};
}
} // namespace conjkit::analysis
