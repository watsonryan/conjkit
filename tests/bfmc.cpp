/**
 * @file bfmc.cpp
 * @brief External trial interchange acceptance and corruption tests.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/bfmc.hpp>
#include <limits>
#include <string>

namespace {
using namespace conjkit;
using namespace conjkit::bfmc;
using namespace std::string_view_literals;
/// @brief Synthetic external study manifest identity.
const auto manifest = digest::sha256("synthetic study v1");
/// @brief Three fixed trials, including closed time and radius boundaries.
const std::string data = "CONJKIT-BFMC/1\n"
                         "primary=12\nsecondary=34\nevent=56\n"
                         "manifest_sha256=" +
                         digest::hex(manifest) +
                         "\n"
                         "created_tai_ns=70\nstart_tai_ns=-100\ntca_tai_ns=0\nstop_tai_ns=200\n"
                         "radius_um=1000000\ntrials=3\n"
                         "model=iid-fixed-sphere\n"
                         "index,duration_ns,closest_tai_ns,minimum_um,hit\n"
                         "0,300,-100,1000001,0\n1,300,0,1000000,1\n2,300,200,0,1\n";

/// @brief Pin the synthetic scope and independently supplied receipt evidence.
/// @param bytes Product whose hash to authorize for this test.
/// @return Expected study and resource limits.
Request request(std::string_view bytes) {
    return {{12, 34, 56, manifest, {-100}, {0}, {200}, 1000000, 3},
            digest::sha256(bytes),
            {80},
            {80},
            .95,
            4096,
            100};
}

/// @brief Replace one source fragment while preserving other bytes.
/// @param original Token to replace.
/// @param replacement New bytes to insert.
/// @return Mutated synthetic product.
std::string changed(std::string_view original, std::string_view replacement) {
    auto pos = data.find(original);
    CHECK(pos != std::string::npos);
    return std::string(data).replace(pos, original.size(), replacement);
}

/// @brief Check a malformed record after deliberately repinning its hash.
/// @param bytes Mutated product bytes.
/// @param error Expected rejection category.
void rejected(std::string_view bytes, Error error) {
    auto result = read(bytes, request(bytes));
    CHECK(!result && result.error().code == error);
}

/// @brief Exercise exact boundary events, immutable source hashes and counts.
void accepted() {
    auto source = data;
    auto q = request(source);
    auto p = read(source, q);
    CHECK(p);
    if (!p) return;
    source.clear();
    const auto expected = requested(q);
    CHECK(p->sample.domain && p->sample.domain->scope == expected.scope);
    CHECK(p->sample.created == Instant{70} && p->sample.received == Instant{80});
    q.scope.primary = 99;
    CHECK(p->sample.domain && p->sample.domain->scope != requested(q).scope);
    CHECK(p->sample.external == digest::sha256(data));
    CHECK(p->sample.counts.trials == 3 && p->sample.counts.hits == 2);
    CHECK(p->sample.confidence == .95 && p->scope.primary == 12 && p->scope.manifest == manifest);
    CHECK(p->created.tai_ns == 70 && p->received.tai_ns == 80 && p->cutoff.tai_ns == 80);
    CHECK(p->bytes == data.size());
    auto zero =
        changed("1,300,0,1000000,1\n2,300,200,0,1", "1,300,0,1000001,0\n2,300,200,1000001,0");
    auto z = read(zero, request(zero));
    CHECK(z && z->sample.counts.hits == 0);
    auto all = changed("1000001,0", "999999,1");
    auto a = read(all, request(all));
    CHECK(a && a->sample.counts.hits == 3);
}

/// @brief Retain the provenance and upper limit of a zero-hit study without adopting zero.
void sequence_test() {
    auto bytes =
        changed("1,300,0,1000000,1\n2,300,200,0,1", "1,300,0,1000001,0\n2,300,200,1000001,0");
    const auto imported = read(bytes, request(bytes));
    CHECK(imported);
    if (!imported) return;
    sequence::Plan plan{};
    plan.sample = sequence::Mode::force;
    plan.sample_relative_target = .1;
    sequence::Engines engines{};
    engines.sample = [sample = imported->sample]() { return sample; };
    auto trace = sequence::run(plan, engines);
    CHECK(trace && trace->adopted == sequence::Code::none && !trace->pc && trace->review);
    CHECK(trace && trace->precision == sequence::Precision::inadequate &&
          trace->sample_fraction == 0.);
    CHECK(trace && trace->sample && trace->sample->external == digest::sha256(bytes));
    CHECK(trace && trace->limits && trace->limits->upper > 0);
}

/// @brief Test the widest representable TAI interval and unsigned radius.
void extrema() {
    auto bytes =
        data.substr(0, data.find("start_tai_ns=")) +
        "start_tai_ns=-9223372036854775808\ntca_tai_ns=0\nstop_tai_ns=9223372036854775807\n"
        "radius_um=18446744073709551615\ntrials=1\nmodel=iid-fixed-sphere\n"
        "index,duration_ns,closest_tai_ns,minimum_um,hit\n"
        "0,18446744073709551615,-9223372036854775808,18446744073709551615,1\n";
    auto q = request(bytes);
    q.scope.start = {std::numeric_limits<std::int64_t>::min()};
    q.scope.stop = {std::numeric_limits<std::int64_t>::max()};
    q.scope.radius_um = std::numeric_limits<std::uint64_t>::max();
    q.scope.trials = 1;
    auto p = read(bytes, q);
    CHECK(p && p->sample.counts.trials == 1 && p->sample.counts.hits == 1);
}

/// @brief Ensure resource limits and local receipt cutoff precede product parsing.
void controls() {
    const auto rejected_request = [](auto mutate, Error expected = Error::request) {
        auto input = request(data);
        mutate(input);
        const auto result = read(data, input);
        return !result && result.error().code == expected;
    };
    auto q = request(data);
    q.cutoff = {79};
    auto later = read("broken", q);
    CHECK(!later && later.error().code == Error::future);
    CHECK(rejected_request([](Request& r) { r.max_bytes = data.size() - 1; }, Error::limit));
    q = request(data);
    q.max_bytes = data.size();
    q.max_trials = 3;
    CHECK(read(data, q));
    CHECK(rejected_request(
        [](Request& r) {
            r.max_bytes = data.size();
            r.max_trials = 2;
        },
        Error::limit));
    CHECK(rejected_request(
        [](Request& r) { r.max_trials = r.scope.trials = sampling::max_trials + 1; },
        Error::limit));

    CHECK(rejected_request([](Request& r) { r.scope.trials = 0; }));
    CHECK(rejected_request([](Request& r) { r.scope.primary = r.scope.secondary; }));
    CHECK(rejected_request([](Request& r) { r.scope.event = 0; }));
    CHECK(rejected_request([](Request& r) { r.scope.tca = {201}; }));
    CHECK(rejected_request([](Request& r) { r.scope.start = r.scope.stop; }));
    CHECK(rejected_request([](Request& r) { r.scope.radius_um = 0; }));
    CHECK(rejected_request([](Request& r) { r.scope.manifest = {}; }));
    CHECK(rejected_request([](Request& r) { r.product = {}; }));
    for (double x : {0., 1., -1., std::numeric_limits<double>::quiet_NaN(),
                     std::numeric_limits<double>::denorm_min()})
        CHECK(rejected_request([x](Request& r) { r.confidence = x; }));
    auto altered = changed("1000001,0", "1000002,0");
    auto mismatch = read(altered, request(data));
    CHECK(!mismatch && mismatch.error().code == Error::digest);
}

/// @brief Verify strict schema, study binding and complete trial coverage.
void corruption() {
    rejected(changed("/1", "/2"), Error::format);
    rejected(changed("primary=12", "primary=12\nprimary=12"), Error::format);
    rejected(changed("primary=12", "primary=" + std::string(130, '1')), Error::format);
    rejected(changed("tca_tai_ns=0", "tca_tai_ns=-0"), Error::format);
    rejected(changed("tca_tai_ns=0", "tca_tai_ns=1"), Error::scope);
    rejected(changed(digest::hex(manifest), std::string(64, 'A')), Error::format);
    rejected(changed("created_tai_ns=70", "created_tai_ns=9223372036854775808"), Error::format);
    for (std::size_t i = 0; i < data.size(); ++i) {
        auto prefix = std::string_view(data).substr(0, i);
        CHECK(!read(prefix, request(prefix)));
    }
    rejected(changed("radius_um", "radius_m"), Error::format);
    rejected(changed("duration_ns", "duration_s"), Error::format);
    rejected(changed("primary=12", "primary=34"), Error::scope);
    rejected(changed("secondary=34", "secondary=12"), Error::scope);
    rejected(changed("event=56", "event=57"), Error::scope);
    rejected(changed(digest::hex(manifest), digest::hex(digest::sha256("different"))),
             Error::scope);
    rejected(changed("created_tai_ns=70", "created_tai_ns=81"), Error::chronology);
    rejected(changed("stop_tai_ns=200", "stop_tai_ns=201"), Error::scope);
    rejected(changed("radius_um=1000000", "radius_um=999999"), Error::scope);
    rejected(changed("trials=3", "trials=2"), Error::scope);
    rejected(changed("iid-fixed-sphere", "adaptive"), Error::format);
    rejected(changed("1,300", "0,300"), Error::sequence);
    rejected(changed("1,300", "3,300"), Error::sequence);
    rejected(changed("1,300", "1,301"), Error::duration);
    rejected(changed("300,-100", "300,-101"), Error::epoch);
    rejected(changed("300,200", "300,201"), Error::epoch);
    rejected(changed("1000000,1", "1000000,0"), Error::outcome);
    rejected(changed("1000001,0", "1000001,1"), Error::outcome);
    rejected(changed("1000001,0", "1000001,2"), Error::outcome);
    rejected(changed("2,300,200,0,1\n", ""), Error::sequence);
    rejected(data + "3,300,0,1,1\n", Error::trailing);
    rejected(data + "\n", Error::trailing);
    rejected(data.substr(0, data.size() - 1), Error::format);
    rejected(changed("\n", "\r\n"), Error::format);
    rejected(changed("1,300", "1,300,1"), Error::format);
    rejected(changed("1,300", "1,300\0"sv), Error::format);
    for (auto bad : {"", "-1", "01", "+1", " 1", "1 ", "1.0", "1e5", "NaN", "18446744073709551616"})
        rejected(changed("1000001,0", std::string(bad) + ",0"), Error::format);
    auto error = read("", request(""));
    CHECK(!error && error.error().line == 1);
}
} // namespace

/// @brief Run external product regression checks.
/// @return Zero when every check passes.
int main() {
    accepted();
    controls();
    extrema();
    sequence_test();
    corruption();
    return finish();
}
