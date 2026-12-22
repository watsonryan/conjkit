/**
 * @file decoders.cpp
 * @brief Give arbitrary bytes to one decoder and require a value or a located reason.
 * @author Watson
 */
#include <conjkit/io/products.hpp>
#include <conjkit/io/readers.hpp>

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <string_view>

namespace {
using namespace conjkit;
using namespace std::chrono;

/// @brief One UTC schedule for every input, so the outcome depends on the bytes alone.
constexpr std::array schedule{io::Offset{2016y / January / 1, 36s},
                              io::Offset{2017y / January / 1, 37s}};
/// @brief Pinned schedule with a fixed coverage end. The message decoders take no schedule.
[[maybe_unused]] constexpr io::OffsetTable table{schedule, 2027y / January / 1};

/// @brief Stop on a rejection that names no reason, which a caller could not report.
/// @tparam T Decoded product type.
/// @param parsed Result of one decoder.
template <class T> void settled(const io::Parsed<T>& parsed) {
    if (!parsed && parsed.error().reason.empty()) std::abort();
}

/// @brief Run the decoder selected at build time on one input.
/// @param bytes Complete candidate document.
void decode(std::string_view bytes) {
#if defined(CONJKIT_FUZZ_CDM_KVN)
    settled(io::parse_cdm_kvn(bytes));
    settled(io::parse_provider_cdm_kvn(bytes));
#elif defined(CONJKIT_FUZZ_OEM_KVN)
    settled(io::parse_oem_kvn(bytes));
    settled(io::parse_provider_oem_kvn(bytes));
#elif defined(CONJKIT_FUZZ_CDM_XML)
    settled(io::parse_cdm_xml(bytes));
    settled(io::parse_provider_cdm_xml(bytes));
#elif defined(CONJKIT_FUZZ_OEM_XML)
    settled(io::parse_oem_xml(bytes));
    settled(io::parse_provider_oem_xml(bytes));
#elif defined(CONJKIT_FUZZ_OCM_KVN)
    settled(io::parse_ocm_kvn(bytes, table));
#elif defined(CONJKIT_FUZZ_CSV)
    settled(io::parse_csv_trajectory(bytes, ReferenceFrame::gcrf, table));
    settled(io::parse_csv_covariance(bytes, ReferenceFrame::gcrf, table));
#elif defined(CONJKIT_FUZZ_EPOCH)
    for (const auto clock : {io::Clock::utc, io::Clock::tai_ns, io::Clock::elapsed_s})
        settled(io::parse_epoch(clock, bytes, table));
    settled(io::parse_utc_label(bytes, table));
#else
#error "Select a decoder with one CONJKIT_FUZZ_<NAME> definition"
#endif
}
} // namespace

/// @brief Entry point called by libFuzzer and by the replay driver.
/// @param data Candidate document, not terminated.
/// @param size Number of bytes.
/// @return Zero. A defect stops the process instead.
extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t* data, std::size_t size) {
    decode({reinterpret_cast<const char*>(data), size});
    return 0;
}
