/**
 * @file products.hpp
 * @brief Decode strict and extended CDM and OEM records while preserving the input bytes.
 * @author Watson
 */
#pragma once

#include <conjkit/contracts.hpp>
#include <conjkit/geometry.hpp>
#include <array>
#include <chrono>
#include <cstddef>
#include <expected>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

/// @brief Host-only product decoding and unit normalization.
namespace conjkit::io {
/// @brief Decoder revision. Decimal unit conversion precedes binary64 rounding.
inline constexpr std::string_view decoder_revision = "conjkit.io.si-decimal.v2";

/// @brief First detected syntax or product validation failure.
struct ParseError {
    std::size_t line;   ///< One-based source line, possibly one past the end.
    std::string reason; ///< Diagnostic for the rejected field or structure.
};
/// @brief Owning product or a line-specific error.
/// @tparam T Decoded product type.
template <class T> using Parsed = std::expected<T, ParseError>;

/// @brief UTC calendar label with no assumed offset from TAI.
struct Utc {
    std::chrono::year_month_day date;        ///< Gregorian UTC date.
    std::chrono::nanoseconds since_midnight; ///< Elapsed nanoseconds on this UTC day.
    /// @brief Order ordinary UTC labels chronologically.
    /// @param lhs First UTC label.
    /// @param rhs Second UTC label.
    /// @return Ordering by date and then nanoseconds.
    friend auto operator<=>(const Utc& lhs, const Utc& rhs) = default;
    /// @brief Convert an ordinary UTC label using a caller-resolved offset.
    /// @param tai_minus_utc TAI minus UTC in whole seconds at this label.
    /// @return TAI nanoseconds since 1970-01-01 TAI or Fault::bad_time for invalid input.
    [[nodiscard]] Result<Instant> to_tai(std::chrono::seconds tai_minus_utc) const noexcept;
};
/// @brief Source frame identifiers preserved without rotation.
using Frame = ReferenceFrame;
/// @brief Provider identity and message creation metadata.
struct Header {
    Utc creation_date;                      ///< UTC creation label.
    std::string originator;                 ///< Provider name as supplied.
    std::optional<std::string> message_id;  ///< Required for CDM and absent for OEM 2.0 here.
    std::optional<std::string> message_for; ///< Optional CDM recipient.
    /// @brief Compare all stored fields for equality.
    friend bool operator==(const Header&, const Header&) = default;
};
/// @brief Cartesian state in the enclosing record's frame.
struct State {
    std::array<double, 3> position_m;   ///< X, Y, Z in meters.
    std::array<double, 3> velocity_m_s; ///< X, Y, Z rates in meters per second.
    /// @brief Compare all stored fields for equality.
    friend bool operator==(const State&, const State&) = default;
};
/// @brief Symmetric covariance ordered R, T, N and their rates, in m², m²/s and m²/s².
using RtnCovariance = Covariance6;
/// @brief Provider metadata retained without inferring a force model.
struct Extension {
    std::string key;          ///< Original field name.
    std::string value;        ///< Trimmed source value including any units.
    bool negative_estimate{}; ///< Negative fitted drag or dissipation estimate flagged for review.
};
/// @brief Provider density forecast and sensitivities before any correction.
struct DensitySensitivity {
    double uncertainty;                 ///< Nonnegative dimensionless forecast uncertainty.
    std::array<double, 3> position_m;   ///< RTN sensitivity in meters.
    std::array<double, 3> velocity_m_s; ///< RTN sensitivity in meters per second.
};
/// @brief One CDM object at closest approach.
struct CdmObject {
    std::string designator;                 ///< Catalog identifier with leading zeros preserved.
    std::string catalog;                    ///< Catalog namespace.
    std::string name;                       ///< Provider object name.
    std::string international_designator;   ///< International launch identifier.
    std::optional<std::string> object_type; ///< Optional object class.
    std::string ephemeris_name;             ///< Source ephemeris label.
    std::string covariance_method;          ///< Provider method label without inferred scaling.
    std::string maneuverable;               ///< Provider maneuverability token.
    Frame frame;                            ///< Frame of the Cartesian state.
    State state;                            ///< SI state at the CDM TCA.
    std::optional<RtnCovariance> covariance_si; ///< Unscaled RTN covariance in SI units.
    std::optional<double>
        covariance_scale{}; ///< Provider scale token, dimensionless and unapplied.
    std::optional<double> exclusion_radius_m{}; ///< Per-object exclusion radius in meters.
    std::vector<Extension> extensions{}; ///< Force, orbit determination and additional fields.
    std::optional<DensitySensitivity> density{}; ///< Complete DCP comment group if present.
};
/// @brief Reported screening period without assumptions about dimension conventions.
struct ScreenPeriod {
    Utc start;                                           ///< Inclusive UTC period start.
    Utc stop;                                            ///< Inclusive UTC period end.
    std::optional<std::string> axes{};                   ///< Provider RTN or TVN frame label.
    std::optional<std::string> shape{};                  ///< Provider BOX or ELLIPSOID label.
    std::optional<std::array<double, 3>> dimensions_m{}; ///< Reported X, Y and Z in meters.
    std::optional<Utc> entry{};                          ///< Reported UTC entry when supplied.
    std::optional<Utc> exit{};                           ///< Reported UTC exit when supplied.
};
/// @brief One CDM 1.0 observation with original evidence.
struct Cdm {
    std::string raw;                          ///< Exact input bytes including line endings.
    Header header;                            ///< Provider record.
    Utc tca;                                  ///< UTC time of closest approach.
    MissMeters miss;                          ///< Exact received distance converted to meters.
    std::string miss_token;                   ///< Original distance numeral.
    std::string miss_unit;                    ///< Original distance unit without brackets.
    std::optional<Probability> pc;            ///< Exact dimensionless Pc in [0,1] when supplied.
    std::optional<std::string> pc_token;      ///< Original probability numeral.
    std::optional<std::string> pc_method;     ///< Provider method label independent of Pc.
    std::array<CdmObject, 2> objects;         ///< OBJECT1 followed by OBJECT2.
    std::optional<double> relative_speed_m_s; ///< Speed in meters per second.
    std::optional<std::array<double, 3>> relative_position_rtn_m;   ///< RTN displacement in meters.
    std::optional<std::array<double, 3>> relative_velocity_rtn_m_s; ///< RTN velocity in m/s.
    std::optional<double> hbr_m{};                 ///< Provider HBR comment in meters.
    std::optional<std::string> screening_option{}; ///< Provider screening option comment.
    std::optional<ScreenPeriod> period{}; ///< Provider screen, independently of eligibility.
};
/// @brief One OEM state and epoch.
struct Sample {
    Utc epoch;   ///< UTC sample label.
    State state; ///< SI state in the segment frame.
    std::optional<std::array<double, 3>>
        acceleration_m_s2{}; ///< Optional Cartesian acceleration in m/s².
    /// @brief Compare all stored fields for equality.
    friend bool operator==(const Sample&, const Sample&) = default;
};
/// @brief One Cartesian covariance block in an OEM segment.
struct OemCovariance {
    Utc epoch;                     ///< UTC covariance epoch.
    Frame frame;                   ///< Cartesian covariance frame.
    CartesianCovariance matrix_si; ///< Full OEM state covariance or a supplied SI sidecar.
    /// @brief Compare all stored fields for equality.
    friend bool operator==(const OemCovariance&, const OemCovariance&) = default;
};
/// @brief One contiguous OEM block with explicit boundaries.
struct Segment {
    Frame frame;                       ///< Frame shared by all samples in this block.
    Utc start;                         ///< Inclusive UTC start.
    Utc stop;                          ///< Inclusive UTC end.
    std::vector<Sample> samples;       ///< Strictly ordered samples including both endpoints.
    std::optional<Utc> usable_start{}; ///< Optional inclusive UTC usable start.
    std::optional<Utc> usable_stop{};  ///< Optional inclusive UTC usable stop.
    std::optional<std::string> interpolation{}; ///< Interpolation method label.
    std::optional<unsigned> degree{};           ///< Interpolation polynomial degree.
    std::vector<OemCovariance> covariances{};   ///< Independent time-ordered Cartesian matrices.
    /// @brief Compare all stored fields for equality.
    friend bool operator==(const Segment&, const Segment&) = default;
};
/// @brief One OEM 2.0 product for a single Earth-orbiting object.
struct Oem {
    std::string raw;               ///< Exact input bytes.
    Header header;                 ///< Provider record.
    std::string object_name;       ///< Name common to every segment.
    std::string object_id;         ///< Identifier common to every segment.
    std::vector<Segment> segments; ///< Ordered blocks with disjoint interiors and explicit gaps.
    /// @brief Compare all stored fields for equality.
    friend bool operator==(const Oem&, const Oem&) = default;
};
/**
 * @brief Decode the supported CDM 1.0 KVN subset.
 * @param bytes Complete document bytes, borrowed for this call.
 * @return Owning Cdm or a ParseError on unsupported or malformed input.
 */
[[nodiscard]] Parsed<Cdm> parse_cdm_kvn(std::string_view bytes);
/**
 * @brief Decode the supported OEM 2.0 KVN subset.
 * @param bytes Complete document bytes, borrowed for this call.
 * @return Owning Oem or a ParseError on unsupported or malformed input.
 */
[[nodiscard]] Parsed<Oem> parse_oem_kvn(std::string_view bytes);
/**
 * @brief Decode the supported CDM 1.0 XML subset.
 * @param bytes Complete document bytes, borrowed for this call.
 * @return Owning Cdm or a ParseError on unsupported or malformed input.
 */
[[nodiscard]] Parsed<Cdm> parse_cdm_xml(std::string_view bytes);
/**
 * @brief Decode the supported OEM 2.0 XML subset.
 * @param bytes Complete document bytes, borrowed for this call.
 * @return Owning Oem or a ParseError on unsupported or malformed input.
 */
[[nodiscard]] Parsed<Oem> parse_oem_xml(std::string_view bytes);
/**
 * @brief Decode the extended CDM KVN grammar with explicit metadata checks.
 * @param bytes Complete borrowed document.
 * @return Owning product with original bytes or the first detected failure.
 */
[[nodiscard]] Parsed<Cdm> parse_provider_cdm_kvn(std::string_view bytes);
/**
 * @brief Decode the extended OEM KVN grammar with explicit metadata checks.
 * @param bytes Complete borrowed document.
 * @return Owning product with original bytes or the first detected failure.
 */
[[nodiscard]] Parsed<Oem> parse_provider_oem_kvn(std::string_view bytes);
/**
 * @brief Decode the extended CDM XML grammar with explicit metadata checks.
 * @param bytes Complete borrowed document.
 * @return Owning product with original bytes or the first detected failure.
 */
[[nodiscard]] Parsed<Cdm> parse_provider_cdm_xml(std::string_view bytes);
/**
 * @brief Decode the extended OEM XML grammar with explicit metadata checks.
 * @param bytes Complete borrowed document.
 * @return Owning product with original bytes or the first detected failure.
 */
[[nodiscard]] Parsed<Oem> parse_provider_oem_xml(std::string_view bytes);
} // namespace conjkit::io
