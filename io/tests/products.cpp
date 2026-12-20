/**
 * @file products.cpp
 * @brief Host product parser regression and rejection cases.
 * @author Watson
 */
#include "../../tests/reporting/fail_fast.hpp"
#include <conjkit/io/products.hpp>

using namespace conjkit;
using namespace conjkit::io;
using namespace std::chrono_literals;

namespace {
/// @brief Mutate a fixture at its first matching token.
/// @param input Source fixture.
/// @param from Required substring.
/// @param to Replacement bytes.
/// @return Altered fixture.
std::string change(std::string input, std::string_view from, std::string_view to) {
    auto pos = input.find(from);
    CHECK(pos != std::string::npos);
    return input.replace(pos, from.size(), to);
}

/// @brief Synthetic CDM through the first object state with mixed SI and kilometer units.
const std::string first = R"(CCSDS_CDM_VERS = 1.0
CREATION_DATE = 2024-02-28T23:59:59.999999999Z
ORIGINATOR = TEST
MESSAGE_ID = 0001
COMMENT original bytes
TCA = 2024-02-29T00:00:00
MISS_DISTANCE = 1.000 [km]
RELATIVE_SPEED = 10 [km/s]
RELATIVE_POSITION_R = 1 [km]
RELATIVE_POSITION_T = 0 [m]
RELATIVE_POSITION_N = 0 [m]
COLLISION_PROBABILITY = 1.00E-07
COLLISION_PROBABILITY_METHOD = TEST
OBJECT = OBJECT1
OBJECT_DESIGNATOR = 001
CATALOG_NAME = TEST
OBJECT_NAME = A
INTERNATIONAL_DESIGNATOR = 2001-001A
EPHEMERIS_NAME = NONE
COVARIANCE_METHOD = CALCULATED
MANEUVERABLE = YES
REF_FRAME = ITRF2014
X = -1 [km]
Y = 2 [m]
Z = 0 [m]
X_DOT = +1.5 [km/s]
Y_DOT = 0 [m/s]
Z_DOT = 1e-2 [m/s]
)";
/// @brief Complete lower triangle with a mixed-unit position block.
const std::string cov = R"(CR_R = 1 [km**2]
CT_R = -1 [m**2]
CT_T = 2 [m**2]
CN_R = 0 [m**2]
CN_T = 0 [m**2]
CN_N = 1 [m**2]
CRDOT_R = 0 [m**2/s]
CRDOT_T = 0 [m**2/s]
CRDOT_N = 0 [m**2/s]
CRDOT_RDOT = 1 [m**2/s**2]
CTDOT_R = 0 [m**2/s]
CTDOT_T = 0 [m**2/s]
CTDOT_N = 0 [m**2/s]
CTDOT_RDOT = 0 [m**2/s**2]
CTDOT_TDOT = 1 [m**2/s**2]
CNDOT_R = 0 [m**2/s]
CNDOT_T = 0 [m**2/s]
CNDOT_N = 0 [m**2/s]
CNDOT_RDOT = 0 [m**2/s**2]
CNDOT_TDOT = 0 [m**2/s**2]
CNDOT_NDOT = 1 [m**2/s**2]
)";
/// @brief Second object with inertial state and no trailing newline.
const std::string second = R"(OBJECT = OBJECT2
OBJECT_DESIGNATOR = 002
CATALOG_NAME = TEST
OBJECT_NAME = B
INTERNATIONAL_DESIGNATOR = 2001-001B
EPHEMERIS_NAME = NONE
COVARIANCE_METHOD = CALCULATED
MANEUVERABLE = NO
REF_FRAME = GCRF
X = 0 [km]
Y = 2 [km]
Z = 0 [km]
X_DOT = 1 [km/s]
Y_DOT = 2 [km/s]
Z_DOT = 3 [km/s])";
/// @brief Verify exact evidence, epoch and unit conversion, covariance and rejection paths.
void cdm_tests() {
    auto bytes = change(first + cov + second, "\n", "\r\n");
    auto c = parse_cdm_kvn(bytes);
    CHECK(c && c->raw == bytes && c->header.message_id == "0001");
    CHECK(parse_cdm_kvn(c->raw)->raw == bytes);
    CHECK(c->header.creation_date.to_tai(37s)->tai_ns + 1 == c->tca.to_tai(37s)->tai_ns);
    CHECK(c->tca.to_tai(37s)->tai_ns == 1709164837000000000LL);
    CHECK(c->miss_token == "1.000" && c->miss_unit == "km");
    CHECK(std::get<Decimal>(c->miss.evidence()).compare_power_of_ten(3) == 0);
    CHECK(c->pc && c->pc_token == "1.00E-07" && c->pc_method == "TEST");
    CHECK(std::get<Decimal>(c->pc->evidence()).compare_power_of_ten(-7) == 0);
    CHECK(c->relative_speed_m_s == 10000 && c->relative_position_rtn_m->at(0) == 1000);
    auto& a = c->objects[0];
    CHECK(a.covariance_method == "CALCULATED" && a.ephemeris_name == "NONE" &&
          a.maneuverable == "YES");
    CHECK(a.designator == "001" && a.frame == Frame::itrf2014 &&
          c->objects[1].frame == Frame::gcrf);
    CHECK(a.state.position_m[0] == -1000 && a.state.position_m[1] == 2 &&
          a.state.velocity_m_s[0] == 1500);
    CHECK(a.covariance_si && !c->objects[1].covariance_si);
    const auto fixed = change(bytes, "CRDOT_RDOT = 1", "CRDOT_RDOT = 0");
    const auto parsed = parse_cdm_kvn(fixed);
    CHECK(parsed && parsed->objects[0].covariance_si &&
          (*parsed->objects[0].covariance_si)[3][3] == 0.);
    CHECK(!parse_cdm_kvn(change(fixed, "CTDOT_RDOT = 0", "CTDOT_RDOT = 1e-20")));
    CHECK(!parse_cdm_kvn(change(fixed, "CRDOT_R = 0", "CRDOT_R = 1e-20")));
    CHECK((*a.covariance_si)[0][0] == 1e6 && (*a.covariance_si)[0][1] == -1 &&
          (*a.covariance_si)[1][0] == -1);
    auto update = parse_cdm_kvn(
        change(change(bytes, "0001", "0002"), "COLLISION_PROBABILITY = 1.00E-07\n", ""));
    CHECK(update && !update->pc && !update->pc_token && update->header.message_id == "0002" &&
          c->pc);
    for (auto good : {"0", "1", "+.1e+1", "9.99999999999999999e-8"})
        CHECK(parse_cdm_kvn(change(bytes, "1.00E-07", good)));
    for (auto bad : {"", "-1", "NaN", "inf", "0 [m]", "1.000000000000000001", "1e", "1e+-2",
                     "1e1000", ".", "1..2", "9223372036854775808", "1\nCOLLISION_PROBABILITY = 0"})
        CHECK(!parse_cdm_kvn(change(bytes, "1.00E-07", bad)));
    for (auto bad : {"2023-02-29T00:00:00", "2024-13-01T00:00:00", "2024-02-29T24:00:00",
                     "2024-02-29T00:00:60", "2024-02-29T00:00:00.1234567890",
                     "2024-02-29T00:00:00+00:00", "2024-02-29"})
        CHECK(!parse_cdm_kvn(change(bytes, "2024-02-29T00:00:00", bad)));
    for (auto bad : {"1", "-1 [m]", "1 [ft]", "1 [km/s]", "1 [m] extra"})
        CHECK(!parse_cdm_kvn(change(bytes, "1.000 [km]", bad)));
    for (auto bad : {"NaN", "1e999", "1e-999", "1.2.3", "12x", "1e+"})
        CHECK(!parse_cdm_kvn(change(bytes, "+1.5", bad)));
    CHECK(!parse_cdm_kvn(change(bytes, "1.0\r", "2.0\r")));
    CHECK(!parse_cdm_kvn(change(bytes, "GCRF", "UNKNOWN")));
    CHECK(!parse_cdm_kvn(change(bytes, "CT_R = -1", "CT_R = 2000")));
    CHECK(!parse_cdm_kvn(change(bytes, "[m**2/s]", "[m**2]")));
    CHECK(!parse_cdm_kvn(change(bytes, "CT_T = 2 [m**2]\n", "")));
    CHECK(!parse_cdm_kvn(change(bytes, "OBJECT2", "OBJECT1")));
    CHECK(!parse_cdm_kvn(first));
    CHECK(!parse_cdm_kvn(change(bytes, "002", "001")));
    CHECK(!parse_cdm_kvn(change(bytes, "X_DOT = +1.5 [km/s]", "X_DOT = +1.5 [km]")));
    CHECK(!parse_cdm_kvn(change(bytes, "RELATIVE_POSITION_T = 0 [m]\n", "")));
    CHECK(!parse_cdm_kvn(change(bytes, "RELATIVE_SPEED = 10", "RELATIVE_SPEED = -10")));
    CHECK(!c->tca.to_tai(-1s));
    CHECK(!c->tca.to_tai(24h));
    auto tiny = parse_cdm_kvn(change(bytes, "1.00E-07", "9.99999999999999999e-8"));
    CHECK(tiny && std::get<Decimal>(tiny->pc->evidence()).compare_power_of_ten(-7) < 0);
    CHECK(!parse_cdm_kvn(bytes + '\0'));
    CHECK(!parse_cdm_kvn(bytes + "\nUNKNOWN = X"));
}
/// @brief Synthetic OEM 2.0 creation metadata.
const std::string oem_header = R"(CCSDS_OEM_VERS = 2.0
CREATION_DATE = 2020-01-01T00:00:00
ORIGINATOR = TEST
)";
/// @brief One UTC segment with two samples in km and km/s.
const std::string block = R"(META_START
OBJECT_NAME = A
OBJECT_ID = 2001-001A
CENTER_NAME = EARTH
REF_FRAME = EME2000
TIME_SYSTEM = UTC
START_TIME = 2020-01-01T00:00:01
STOP_TIME = 2020-01-01T00:00:02
META_STOP
2020-01-01T00:00:01 1 2 3 -4 5 6
2020-01-01T00:00:02 2 3 4 5 6 7
)";
/// @brief Verify segment identity, boundary checks, gaps and SI conversion.
void oem_tests() {
    auto bytes = oem_header + block;
    auto later = block;
    for (auto pos = later.find("2020-01-01"); pos != std::string::npos;
         pos = later.find("2020-01-01"))
        later[pos + 9] = '2';
    auto o = parse_oem_kvn(bytes + later);
    CHECK(o && o->raw == bytes + later && o->segments.size() == 2);
    CHECK(o->segments[0].samples[0].state.velocity_m_s[0] == -4000);
    CHECK(o->segments[1].samples[1].state.position_m[2] == 4000);
    CHECK(!parse_oem_kvn(bytes + block));
    // Different velocity samples at the same epoch cannot form one time series.
    auto touching = block;
    for (int row = 0; row < 2; ++row)
        touching = change(touching, "00:00:02", "00:00:03");
    for (int row = 0; row < 2; ++row)
        touching = change(touching, "00:00:01", "00:00:02");
    CHECK(!parse_oem_kvn(bytes + touching));
    CHECK(!parse_provider_oem_kvn(bytes + touching));
    // Even a one-nanosecond gap distinguishes the samples. Keep both velocities.
    auto gap = change(touching, "00:00:02\n", "00:00:02.000000001\n");
    gap = change(gap, "00:00:02 1", "00:00:02.000000001 1");
    const auto separated = parse_provider_oem_kvn(bytes + gap);
    CHECK(separated && separated->segments.size() == 2 &&
          separated->segments[0].stop < separated->segments[1].start);
    CHECK(separated->segments[0].samples.back().state.velocity_m_s[0] == 5000);
    CHECK(separated->segments[1].samples.front().state.velocity_m_s[0] == -4000);
    CHECK(!parse_provider_oem_kvn(bytes + block));
    CHECK(!parse_oem_kvn(bytes + change(later, "001A", "001B")));
    CHECK(!parse_oem_kvn(change(bytes, "UTC", "TAI")));
    CHECK(!parse_oem_kvn(change(bytes, "EARTH", "Earth")));
    CHECK(parse_provider_oem_kvn(change(bytes, "EARTH", "Earth")));
    CHECK(!parse_provider_oem_kvn(change(bytes, "EARTH", "Mars")));
    CHECK(!parse_oem_kvn(change(bytes, "EARTH", "MARS")));
    CHECK(!parse_oem_kvn(change(bytes, "02 2", "01 2")));
    CHECK(!parse_oem_kvn(change(bytes, "01 1", "00 1")));
    CHECK(!parse_oem_kvn(change(bytes, "6 7", "6")));
    CHECK(!parse_oem_kvn(bytes + "COVARIANCE_START\n"));
    CHECK(!parse_oem_kvn(bytes + " 1 2 3\n"));
    CHECK(!parse_oem_kvn(oem_header));
}
/// @brief Validate provider comments, optional OD metadata and OEM covariance rows.
void provider_tests() {
    auto cdm = change(first + cov + second, "OBJECT = OBJECT1",
                      "COMMENT HBR = 0.01 [km]\nOBJECT = OBJECT1");
    cdm = change(cdm, "X = -1",
                 "GRAVITY_MODEL = EXAMPLE\nCOMMENT COVARIANCE_SCALE_FACTOR = 2\nCOMMENT "
                 "EXCLUSION_VOLUME_RADIUS = 4 [m]\nACTUAL_OD_SPAN = 2 [d]\nCD_AREA_OVER_MASS = "
                 "-0.1 [m**2/kg]\nX = -1");
    cdm = change(cdm, "[km**2]", "[km^2]");
    cdm = change(cdm, "2024-02-29", "2024-060");
    const std::string screen = R"(START_SCREEN_PERIOD = 2024-059T00:00:00
STOP_SCREEN_PERIOD = 2024-061T00:00:00
SCREEN_VOLUME_FRAME = RTN
SCREEN_VOLUME_SHAPE = BOX
SCREEN_VOLUME_X = 1 [km]
SCREEN_VOLUME_Y = 20 [m]
SCREEN_VOLUME_Z = 2 [km]
SCREEN_ENTRY_TIME = 2024-060T00:00:00
SCREEN_EXIT_TIME = 2024-060T01:00:00
)";
    cdm = change(cdm, "COLLISION_PROBABILITY =", screen + "COLLISION_PROBABILITY =");
    cdm = change(cdm, "X = -1", R"(COMMENT DCP Density Forecast Uncertainty = 0.2
COMMENT DCP Sensitivity Vector RTN Pos = 1 2 3 [m]
COMMENT DCP Sensitivity Vector RTN Vel = -1 0 3 [m/sec]
X = -1)");
    CHECK(!parse_provider_cdm_kvn(change(cdm, "[m/sec]", "[km/s]")));
    CHECK(
        !parse_provider_cdm_kvn(change(cdm, "DCP Density Forecast Uncertainty", "other comment")));
    CHECK(!parse_provider_cdm_kvn(change(cdm, "SCREEN_VOLUME_Y = 20", "SCREEN_VOLUME_Y = -1")));
    CHECK(!parse_provider_cdm_kvn(change(cdm, "2024-061", "2024-058")));
    CHECK(!parse_provider_cdm_kvn(
        change(cdm, "SCREEN_EXIT_TIME = 2024-060", "SCREEN_EXIT_TIME = 2024-062")));
    CHECK(!parse_provider_cdm_kvn(
        change(cdm, "GRAVITY_MODEL = EXAMPLE", "OBS_AVAILABLE = 2\nOBS_USED = 3")));
    CHECK(!parse_cdm_kvn(cdm));
    auto c = parse_provider_cdm_kvn(cdm);
    CHECK(c && c->raw == cdm && c->hbr_m == 10 && c->objects[0].exclusion_radius_m == 4);
    CHECK(c->objects[0].density && c->objects[0].density->velocity_m_s[0] == -1);
    CHECK(c->period && c->period->dimensions_m->at(0) == 1000 &&
          c->period->dimensions_m->at(1) == 20);
    CHECK(c->objects[0].covariance_scale == 2 && !c->objects[1].covariance_scale);
    CHECK((*c->objects[0].covariance_si)[0][0] == 1e6 &&
          c->objects[0].extensions.back().negative_estimate);
    CHECK(!parse_provider_cdm_kvn(change(cdm, "FACTOR = 2", "FACTOR = 0")));
    CHECK(!parse_provider_cdm_kvn(
        change(cdm, "FACTOR = 2", "FACTOR = 2\nCOMMENT COVARIANCE_SCALE_FACTOR = 3")));
    CHECK(!parse_provider_cdm_kvn(change(cdm, "2 [d]", "2 [s]")));
    CHECK(!parse_provider_cdm_kvn(change(cdm, "[km^2]", "[km^2/s]")));
    CHECK(!parse_provider_cdm_kvn(change(cdm, "GRAVITY_MODEL", "UNKNOWN")));
    CHECK(!parse_provider_cdm_kvn(change(cdm, "1.00E-07", "NaN")));
    auto oem = change(oem_header + block, "STOP_TIME",
                      "USEABLE_START_TIME = 2020-001T00:00:01.5\nSTOP_TIME");
    oem = change(oem, "META_STOP", "INTERPOLATION = LINEAR\nINTERPOLATION_DEGREE = 1\nMETA_STOP");
    oem = change(oem, "-4 5 6", "-4 5 6 1 2 3");
    oem = change(oem, "5 6 7", "5 6 7 4 5 6");
    oem += R"(COVARIANCE_START
EPOCH = 2020-001T00:00:02
COV_REF_FRAME = GCRF
1
0.5 2
0 0 3
0 0 0 4
0 0 0 0 5
0 0 0 0 0 6
COVARIANCE_STOP
)";
    CHECK(!parse_oem_kvn(oem));
    auto o = parse_provider_oem_kvn(oem);
    CHECK(o && o->raw == oem);
    auto& s = o->segments[0];
    CHECK(s.degree == 1 && s.interpolation == "LINEAR" && s.usable_start->since_midnight == 1500ms);
    CHECK(s.samples[1].acceleration_m_s2->at(1) == 5000);
    CHECK(s.covariances.size() == 1 && s.covariances[0].frame == Frame::gcrf);
    CHECK(std::get<conjkit::Covariance6>(s.covariances[0].matrix_si)[0][1] == 500000 &&
          std::get<conjkit::Covariance6>(s.covariances[0].matrix_si)[5][5] == 6000000);
    CHECK(!parse_provider_oem_kvn(change(oem, "0.5 2", "2 2")));
    const auto fixed = change(oem, "0 0 0 4\n", "0 0 0 0\n");
    CHECK(parse_provider_oem_kvn(fixed));
    CHECK(!parse_provider_oem_kvn(change(fixed, "0 0 0 0 5", "0 0 0 1e-20 5")));
    CHECK(!parse_provider_oem_kvn(change(oem, "0.5 2", "2")));
    CHECK(!parse_provider_oem_kvn(change(oem, "00:00:01.5", "00:00:03.5")));
    CHECK(!parse_provider_oem_kvn(change(oem, "DEGREE = 1", "DEGREE = 0")));
    CHECK(!parse_provider_oem_kvn(change(oem, "-4 5 6 1 2 3", "-4 5 6")));
    CHECK(!parse_provider_oem_kvn(
        change(oem, "EPOCH = 2020-001T00:00:02", "EPOCH = 2020-001T00:00:03")));
}
/// @brief Keep each XML comment with its enclosing segment on either side of OBJECT.
/// @param input Two distinct synthetic CDM segments without provider assignments.
void xml_comment_ownership(const std::string& input) {
    const std::string leading = R"(<COMMENT>COVARIANCE_SCALE_FACTOR = 3</COMMENT>
<COMMENT>EXCLUSION_VOLUME_RADIUS = 7 [m]</COMMENT>
<COMMENT>OD_DATA_SOURCE = SECOND</COMMENT>
<COMMENT>DCP Density Forecast Uncertainty = 0.2</COMMENT>
<COMMENT>DCP Sensitivity Vector RTN Pos = 1 2 3 [m]</COMMENT>
<COMMENT>DCP Sensitivity Vector RTN Vel = -3 -2 -1 [m/s]</COMMENT>
)";
    const std::string second = "<OBJECT>OBJECT2</OBJECT>";
    for (bool before : {true, false}) {
        const auto text = change(input, second, before ? leading + second : second + leading);
        const auto result = parse_provider_cdm_xml(text);
        CHECK(result && result->raw == text);
        const auto& a = result->objects[0];
        const auto& b = result->objects[1];
        CHECK(!a.covariance_scale && !a.exclusion_radius_m && !a.density && a.extensions.empty());
        CHECK(b.covariance_scale == 3 && b.exclusion_radius_m == 7);
        CHECK(b.extensions.size() == 1 && b.extensions[0].key == "OD_DATA_SOURCE" &&
              b.extensions[0].value == "SECOND");
        CHECK(b.density && b.density->uncertainty == .2 && b.density->position_m[2] == 3 &&
              b.density->velocity_m_s[0] == -3);
    }
    const auto both = change(change(input, second, leading + second), "<OBJECT>OBJECT1",
                             "<COMMENT>COVARIANCE_SCALE_FACTOR = 2</COMMENT><OBJECT>OBJECT1");
    const auto result = parse_provider_cdm_xml(both);
    CHECK(result && result->objects[0].covariance_scale == 2 &&
          result->objects[1].covariance_scale == 3);
    CHECK(!parse_provider_cdm_xml(change(both, second, second + leading)));
    CHECK(!parse_provider_cdm_xml(
        change(input, "<metadata>", "<metadata><COMMENT>HBR = 8 [m]</COMMENT>")));
    CHECK(!parse_provider_cdm_xml(
        change(input, "</relativeMetadataData>", leading + "</relativeMetadataData>")));
    CHECK(!parse_provider_cdm_xml(change(both, "OBJECT2", "OBJECT1")));
    const auto swapped =
        change(change(change(both, "OBJECT1", "OTHER"), "OBJECT2", "OBJECT1"), "OTHER", "OBJECT2");
    CHECK(!parse_provider_cdm_xml(swapped));
    const auto split =
        change(change(input, "</stateVector>",
                      "<COMMENT>DCP Density Forecast Uncertainty = 0.2</COMMENT></stateVector>"),
               second,
               "<COMMENT>DCP Sensitivity Vector RTN Pos = 1 2 3 [m]</COMMENT>"
               "<COMMENT>DCP Sensitivity Vector RTN Vel = -3 -2 -1 [m/s]</COMMENT>" +
                   second);
    CHECK(!parse_provider_cdm_xml(split));
    // A leading comment must retain its source line after segment ownership is resolved.
    const auto invalid =
        change(input, second, "\n<COMMENT>EXCLUSION_VOLUME_RADIUS = -7 [m]</COMMENT>\n" + second);
    const auto reason = parse_provider_cdm_xml(invalid);
    CHECK(!reason && reason.error().line == 18);
}
/// @brief Verify restricted XML decoding, line mapping and malformed input rejection.
void xml_tests() {
    const std::string xml = R"(<oem id="CCSDS_OEM_VERS" version="2.0">
<header><CREATION_DATE>2020-01-01T00:00:00</CREATION_DATE><ORIGINATOR>TEST</ORIGINATOR></header>
<body><segment><metadata>
<OBJECT_NAME>A</OBJECT_NAME><OBJECT_ID>2001-001A</OBJECT_ID>
<CENTER_NAME>EARTH</CENTER_NAME><REF_FRAME>GCRF</REF_FRAME>
<TIME_SYSTEM>UTC</TIME_SYSTEM><START_TIME>2020-01-01T00:00:01</START_TIME>
<STOP_TIME>2020-01-01T00:00:01</STOP_TIME></metadata>
<data><stateVector><EPOCH>2020-01-01T00:00:01</EPOCH>
<X units="km">1</X><Y units="km">2</Y><Z units="km">3</Z>
<X_DOT units="km/s">-4</X_DOT><Y_DOT units="km/s">5</Y_DOT><Z_DOT units="km/s">6</Z_DOT>
</stateVector></data></segment></body></oem>)";
    auto o = parse_oem_xml(xml);
    CHECK(o && o->raw == xml && o->segments.front().samples.front().state.velocity_m_s[0] == -4000);
    CHECK(!parse_oem_xml(change(xml, "km/s", "m/s")));
    CHECK(!parse_oem_xml(change(xml, "</X>", "</Y>")));
    CHECK(!parse_oem_xml(change(xml, "TEST", "&amp;")));
    CHECK(!parse_oem_xml("<!DOCTYPE oem>" + xml));
    CHECK(!parse_oem_xml(xml + xml));
    auto bad = parse_oem_xml(change(xml, "UTC", "GPS"));
    CHECK(!bad && bad.error().line == 6);
    const std::string head = R"(<?xml version="1.0" encoding="UTF-8"?>
<cdm id="CCSDS_CDM_VERS" version="1.0">
<header><CREATION_DATE>2024-02-28T00:00:00</CREATION_DATE><ORIGINATOR>TEST</ORIGINATOR>
<MESSAGE_ID>0001</MESSAGE_ID></header><body>
<relativeMetadataData><TCA>2024-02-29T00:00:00</TCA>
<MISS_DISTANCE units="km">1.000</MISS_DISTANCE>
<COLLISION_PROBABILITY>1.00E-07</COLLISION_PROBABILITY></relativeMetadataData>)";
    const std::string object = R"(<segment><metadata>
<OBJECT>OBJECT1</OBJECT><OBJECT_DESIGNATOR>001</OBJECT_DESIGNATOR>
<CATALOG_NAME>TEST</CATALOG_NAME><OBJECT_NAME>A</OBJECT_NAME>
<INTERNATIONAL_DESIGNATOR>2001-001A</INTERNATIONAL_DESIGNATOR>
<EPHEMERIS_NAME>NONE</EPHEMERIS_NAME><COVARIANCE_METHOD>CALCULATED</COVARIANCE_METHOD>
<MANEUVERABLE>YES</MANEUVERABLE><REF_FRAME>ITRF2014</REF_FRAME></metadata>
<data><stateVector>
<X units="km">-1</X><Y units="m">2</Y><Z units="m">0</Z>
<X_DOT units="km/s">+1.5</X_DOT><Y_DOT units="m/s">0</Y_DOT><Z_DOT units="m/s">1e-2</Z_DOT>
</stateVector></data></segment>)";
    auto input = head + object + change(change(object, "OBJECT1", "OBJECT2"), ">001<", ">002<") +
                 "</body></cdm>";
    xml_comment_ownership(input);
    auto more = change(
        input, "<cdm id=",
        R"(<cdm xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:noNamespaceSchemaLocation="local.xsd" id=)");
    more = change(more, "</relativeMetadataData>",
                  "<COMMENT>HBR = 8 [m]</COMMENT></relativeMetadataData>");
    more = change(more, "</metadata>", "<COMMENT>COVARIANCE_SCALE_FACTOR = 3</COMMENT></metadata>");
    more = change(more, "<data>", R"(<data><odParameters><OBS_USED>5</OBS_USED></odParameters>)");
    auto extended = parse_provider_cdm_xml(more);
    CHECK(extended && extended->hbr_m == 8 && extended->raw == more &&
          extended->objects[0].covariance_scale == 3);
    CHECK(!parse_cdm_xml(more));
    CHECK(!parse_provider_cdm_xml(change(more, "local.xsd", "&xxe;")));
    CHECK(!parse_provider_cdm_xml(change(more, "<cdm ", "<cdm version=\"1.0\" ")));
    CHECK(!parse_provider_cdm_xml(change(more, "<cdm ", "<!DOCTYPE cdm><cdm ")));
    CHECK(!parse_provider_cdm_xml(change(more, "<OBS_USED>5", "<OBS_USED>-1")));
    CHECK(!parse_provider_cdm_xml(change(more, "HBR = 8", "HBR = NaN")));
    auto accel = change(
        xml, "</stateVector>",
        R"(<X_DDOT units="km/s**2">1</X_DDOT><Y_DDOT units="km/s**2">2</Y_DDOT><Z_DDOT units="km/s**2">3</Z_DDOT></stateVector>)");
    std::string matrix = "<covarianceMatrix><EPOCH>2020-001T00:00:01</EPOCH>";
    const std::string names[] = {"X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j <= i; ++j) {
            auto tag = "C" + names[i] + "_" + names[j];
            matrix += "<" + tag + " units=\"" +
                      (i < 3   ? "km**2"
                       : j < 3 ? "km**2/s"
                               : "km**2/s**2") +
                      "\">" + (i == j ? "1" : "0") + "</" + tag + ">";
        }
    accel = change(accel, "</data>", matrix + "</covarianceMatrix></data>");
    CHECK(
        !parse_provider_oem_xml(change(xml, "<oem ", "<oem xsi:noNamespaceSchemaLocation=\"x\" ")));
    CHECK(!parse_provider_oem_xml(change(xml, "<oem ", "<oem xmlns=\"x\" ")));
    CHECK(!parse_provider_oem_xml(change(xml, "TEST", "&external;")));
    CHECK(!parse_provider_oem_xml(change(xml, "TEST", "T\nMETA_STOP")));
    CHECK(!parse_provider_cdm_xml(
        change(more, "</stateVector>",
               "</stateVector><covarianceMatrix><COMMENT>empty</COMMENT></covarianceMatrix>")));
    auto extended_oem = parse_provider_oem_xml(accel);
    CHECK(extended_oem && extended_oem->segments[0].samples[0].acceleration_m_s2->at(2) == 3000);
    CHECK(std::get<conjkit::Covariance6>(
              extended_oem->segments[0].covariances.at(0).matrix_si)[5][5] == 1e6);
    CHECK(!parse_provider_oem_xml(change(accel, "km**2/s", "m**2/s")));
    CHECK(!parse_provider_oem_xml(change(accel, "</CX_X>", "</CY_Y>")));
    auto c = parse_cdm_xml(input);
    CHECK(c && c->raw == input && c->pc_token == "1.00E-07" &&
          c->objects[0].state.position_m[0] == -1000);
    CHECK(!parse_cdm_xml(change(input, "1.00E-07", "1.1")));
    CHECK(!parse_cdm_xml(change(input, " units=\"km\"", "")));
    CHECK(!parse_cdm_xml(change(input, "<metadata>", "<header>")));
    CHECK(!parse_cdm_xml(
        change(input, "</stateVector>", "</stateVector><covarianceMatrix></covarianceMatrix>")));
    for (std::size_t i = 0; i < input.size(); ++i)
        CHECK(!parse_cdm_xml(std::string_view(input).substr(0, i)));
}
} // namespace
/// @brief Run all host parser cases.
/// @return Zero on success.
int main() {
    cdm_tests();
    oem_tests();
    provider_tests();
    xml_tests();
}
