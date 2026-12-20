/**
 * @file units.cpp
 * @brief Compare dimensional KVN and XML fields with independently rounded SI values.
 * @author Watson
 */
#include "../../tests/reporting/check.hpp"
#include <conjkit/io/products.hpp>
#include <bit>
#include <cstdint>
#include <limits>
#include <string>

namespace {
using namespace conjkit::io;
using namespace std::string_literals;

/// @brief Directly rounded SI decimals. Each scaled source rounds differently if multiplied in
/// binary.
constexpr double position = 0x1.ab3f00020c49cp+22;  ///< 7000000.002 m.
constexpr double velocity = -0x1.d4c000000157ap+12; ///< -7500.000000005 m/s.
constexpr double variance = 0x1.4000000338a24p+3;   ///< 10.000000006 in SI units.
constexpr double cross = -0x1.47ae27ceaeacep-7;     ///< -0.010000009 in SI units.

/// @brief Require identical binary64 values, including the sign of a zero.
/// @param actual Decoded SI value.
/// @param expected Independently rounded SI value.
/// @return True if the bits match.
bool same(double actual, double expected) {
    return std::bit_cast<std::uint64_t>(actual) == std::bit_cast<std::uint64_t>(expected);
}

/// @brief Use one set of field names and values for XML and KVN fixtures.
/// @param xml Emit XML when true.
/// @param oem Emit an OEM with the required implicit KVN units when true.
/// @param reverse Interchange the CDM object carrying kilometer units.
/// @return Complete synthetic product bytes.
std::string fixture(bool xml, bool oem, bool reverse = false) {
    std::string doc;
    const auto tag = [&](std::string_view text) {
        if (xml) doc += text;
    };
    const auto row = [&](std::string_view text) {
        if (!xml) {
            doc += text;
            doc += '\n';
        }
    };
    const auto field = [&](std::string name, std::string value, std::string unit = "") {
        if (xml)
            doc += "<" + name + (unit.empty() ? "" : " units=\"" + unit + "\"") + ">" + value +
                   "</" + name + ">\n";
        else
            row(name + " = " + value + (unit.empty() ? "" : " [" + unit + "]"));
    };
    const std::string epoch = "2024-02-29T00:00:01";
    row(oem ? "CCSDS_OEM_VERS = 2.0" : "CCSDS_CDM_VERS = 1.0");
    tag(oem ? R"(<oem id="CCSDS_OEM_VERS" version="2.0">)"
            : R"(<cdm id="CCSDS_CDM_VERS" version="1.0">)");
    tag("<header>");
    field("CREATION_DATE", "2024-02-28T00:00:00");
    field("ORIGINATOR", "TEST");
    if (!oem) field("MESSAGE_ID", "DECIMAL");
    tag("</header><body>");
    if (!oem) {
        tag("<relativeMetadataData>");
        field("TCA", epoch);
        field("MISS_DISTANCE", "1", "m");
        field("RELATIVE_SPEED", "+7.500000000005", "km/s");
        tag("</relativeMetadataData>");
    }
    for (int id = 1; id <= (oem ? 1 : 2); ++id) {
        const auto number = std::to_string(id);
        const bool km = oem || ((id == 1) != reverse);
        const auto prefix = km ? "k"s : ""s;
        tag("<segment><metadata>");
        if (oem) {
            row("META_START");
            field("OBJECT_NAME", "TEST");
            field("OBJECT_ID", "2024-001A");
            field("CENTER_NAME", "EARTH");
            field("REF_FRAME", "GCRF");
            field("TIME_SYSTEM", "UTC");
            field("START_TIME", epoch);
            field("STOP_TIME", epoch);
            row("META_STOP");
        } else {
            field("OBJECT", "OBJECT" + number);
            field("OBJECT_DESIGNATOR", number);
            field("CATALOG_NAME", "TEST");
            field("OBJECT_NAME", "TEST-" + number);
            field("INTERNATIONAL_DESIGNATOR", "TEST-" + number);
            field("EPHEMERIS_NAME", "NONE");
            field("COVARIANCE_METHOD", "CALCULATED");
            field("MANEUVERABLE", "NO");
            field("REF_FRAME", "GCRF");
        }
        tag("</metadata><data><stateVector>");
        if (oem && !xml)
            row(epoch + " 7000.000002 0 0 -7500000000005e-12 0 0 -7500000000005e-12 0 0");
        else {
            if (oem) field("EPOCH", epoch);
            field("X", km ? "7000.000002" : "7000000.002", prefix + "m");
            for (auto name : {"Y", "Z"})
                field(name, "-0.00E+2", prefix + "m");
            field("X_DOT", km ? "-7500000000005e-12" : "-7500.000000005", prefix + "m/s");
            for (auto name : {"Y_DOT", "Z_DOT"})
                field(name, "0", prefix + "m/s");
            if (oem) {
                field("X_DDOT", "-7500000000005e-12", "km/s**2");
                field("Y_DDOT", "0", "km/s**2");
                field("Z_DDOT", "0", "km/s**2");
            }
        }
        tag("</stateVector><covarianceMatrix>");
        if (oem) {
            row("COVARIANCE_START");
            field("EPOCH", epoch);
        }
        constexpr const char* rtn[] = {"R", "T", "N", "RDOT", "TDOT", "NDOT"};
        constexpr const char* xyz[] = {"X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"};
        const auto axes = oem ? xyz : rtn;
        for (int i = 0; i < 6; ++i) {
            std::string line;
            for (int j = 0; j <= i; ++j) {
                const auto value = i == j ? (km ? "+10000000006E-15" : "10.000000006")
                                          : (km ? "-1.0000009E-8" : "-0.010000009");
                if (oem && !xml)
                    line += " "s + value;
                else
                    field("C"s + axes[i] + "_" + axes[j], value,
                          prefix + (i < 3   ? "m**2"
                                    : j < 3 ? "m**2/s"
                                            : "m**2/s**2"));
            }
            if (oem) row(line);
        }
        if (oem) row("COVARIANCE_STOP");
        tag("</covarianceMatrix></data></segment>");
    }
    tag(oem ? "</body></oem>" : "</body></cdm>");
    return doc;
}

/// @brief Compare every element with the SI oracle.
/// @param state Decoded state.
/// @param matrix Decoded covariance.
void verify(const State& state, const RtnCovariance& matrix) {
    CHECK(same(state.position_m[0], position));
    CHECK(same(state.velocity_m_s[0], velocity));
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            CHECK(same(matrix[i][j], i == j ? variance : cross));
}

/// @brief Verify decimal exponents, dimensions and binary64 boundaries independently.
/// @param xml Select XML or KVN.
void boundaries(bool xml) {
    const auto original = fixture(xml, false);
    const auto parse = [&](const std::string& value) {
        auto bytes = original;
        bytes.replace(bytes.find("7000.000002"), 11, value);
        return xml ? parse_cdm_xml(bytes) : parse_cdm_kvn(bytes);
    };
    for (auto token : {"1e+", "1e--1", "1e+-1", "1ee1", "1.2.3", "1e99999999999999", "1e306",
                       "1e-327", "0e+", "nan"}) {
        const auto result = parse(token);
        CHECK(!result && result.error().line != 0 && !result.error().reason.empty());
    }
    for (const auto& [token, expected] :
         {std::pair{"-0e+10", -0.}, std::pair{"5e-327", std::numeric_limits<double>::denorm_min()},
          std::pair{"+1.7976931348623157e+305", std::numeric_limits<double>::max()},
          std::pair{".00100000000000000011102230246251565404236316680908203125", 1.},
          std::pair{".00100000000000000011102230246251565404236316680908203126",
                    0x1.0000000000001p+0}}) {
        const auto result = parse(token);
        CHECK(result && same(result->objects[0].state.position_m[0], expected));
    }
    auto wrong = original;
    wrong.replace(wrong.find("km**2/s"), 7, "km**2");
    const auto bad = xml ? parse_cdm_xml(wrong) : parse_cdm_kvn(wrong);
    CHECK(!bad && bad.error().reason == "wrong covariance units");
}
} // namespace

/// @brief Check all strict and extended readers for equivalent representations.
/// @return Nonzero if any unit, raw-input or rounding assertion failed.
int main() {
    for (bool xml : {false, true}) {
        for (bool reverse : {false, true}) {
            const auto raw = fixture(xml, false, reverse);
            for (const auto parse : {xml ? parse_cdm_xml : parse_cdm_kvn,
                                     xml ? parse_provider_cdm_xml : parse_provider_cdm_kvn}) {
                const auto result = parse(raw);
                CHECK(result && result->raw == raw && result->relative_speed_m_s == -velocity);
                if (!result) continue;
                for (const auto& object : result->objects) {
                    CHECK(object.covariance_si);
                    if (object.covariance_si) verify(object.state, *object.covariance_si);
                }
            }
        }
        const auto raw = fixture(xml, true);
        const auto result = xml ? parse_provider_oem_xml(raw) : parse_provider_oem_kvn(raw);
        CHECK(result && result->raw == raw);
        if (result) {
            const auto& segment = result->segments.at(0);
            const auto& sample = segment.samples.at(0);
            CHECK(sample.acceleration_m_s2 && same(sample.acceleration_m_s2->at(0), velocity));
            verify(sample.state,
                   std::get<conjkit::Covariance6>(segment.covariances.at(0).matrix_si));
        }
        boundaries(xml);
    }
    return finish();
}
