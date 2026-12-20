/**
 * @file digest.cpp
 * @brief Compute the FIPS 180-4 SHA-256 digest of canonical ground data.
 * @author Watson
 */
#include <conjkit/digest.hpp>
#include <algorithm>
#include <bit>

namespace conjkit::digest {
namespace {
/// @brief FIPS 180-4 section 4.2.2 round constants.
constexpr std::uint32_t k[] = {
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
} // namespace
void Sha256::compress() noexcept {
    using std::rotr;
    std::uint32_t w[64]{};
    for (unsigned i = 0; i < 64; ++i)
        w[i / 4] = w[i / 4] << 8 | std::to_integer<unsigned>(block_[i]);
    for (unsigned i = 16; i < 64; ++i) {
        const auto x = w[i - 15], y = w[i - 2];
        w[i] = w[i - 16] + (rotr(x, 7) ^ rotr(x, 18) ^ (x >> 3)) + w[i - 7] +
               (rotr(y, 17) ^ rotr(y, 19) ^ (y >> 10));
    }
    auto [a, b, c, d, e, f, g, h] = state_;
    for (unsigned i = 0; i < 64; ++i) {
        const auto t =
            h + (rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25)) + ((e & f) ^ (~e & g)) + k[i] + w[i];
        const auto u = (rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22)) + ((a & b) ^ (b & c) ^ (c & a));
        h = g;
        g = f;
        f = e;
        e = d + t;
        d = c;
        c = b;
        b = a;
        a = t + u;
    }
    const std::array words{a, b, c, d, e, f, g, h};
    for (unsigned i = 0; i < 8; ++i)
        state_[i] += words[i];
}
void Sha256::update(std::span<const std::byte> data) noexcept {
    while (!data.empty()) {
        const auto used = count_ % 64;
        const auto length = std::min<std::size_t>(64 - used, data.size());
        std::copy_n(data.data(), length, block_.data() + used);
        count_ += length;
        data = data.subspan(length);
        if (count_ % 64 == 0) compress();
    }
}
Hash Sha256::finish() const noexcept {
    auto copy = *this;
    std::array<std::byte, 72> pad{std::byte{0x80}};
    const auto size = 72 - (count_ + 8) % 64;
    for (unsigned i = 0; i < 8; ++i)
        pad[size - 1 - i] = std::byte((count_ * 8) >> (8 * i));
    copy.update(std::span{pad}.first(size));
    Hash result{};
    for (unsigned i = 0; i < 32; ++i)
        result[i] = static_cast<std::uint8_t>(copy.state_[i / 4] >> (24 - 8 * (i % 4)));
    return result;
}
Hash sha256(std::string_view content) noexcept {
    Sha256 hash;
    hash.update(std::as_bytes(std::span{content}));
    return hash.finish();
}
std::string hex(const Hash& hash) {
    constexpr char alphabet[] = "0123456789abcdef";
    std::string output;
    output.reserve(64);
    for (auto byte : hash) {
        output += alphabet[byte >> 4];
        output += alphabet[byte & 15];
    }
    return output;
}
} // namespace conjkit::digest
