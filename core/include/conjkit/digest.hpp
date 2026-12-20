/**
 * @file digest.hpp
 * @brief Streaming SHA-256 for reproducible input and result identities.
 * @author Watson
 */
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>

/// @brief Bytewise content identity for offline ground records.
namespace conjkit::digest {
/// @brief SHA-256 in standard most-significant-byte-first order.
using Hash = std::array<std::uint8_t, 32>;

/// @brief Fixed storage SHA-256 state. A stream must be shorter than 2^61 bytes.
class Sha256 {
  public:
    /// @brief Append exact bytes including any embedded zeros.
    /// @param data Next bytes in order, with no inserted delimiter.
    void update(std::span<const std::byte> data) noexcept;
    /// @brief Snapshot the current digest while leaving the stream open.
    /// @return The digest of the unpadded bytes supplied so far.
    [[nodiscard]] Hash finish() const noexcept;

  private:
    /// @brief Fold one complete message block into the running state.
    void compress() noexcept;
    std::array<std::uint32_t, 8> state_{0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u,
                                        0xa54ff53au, 0x510e527fu, 0x9b05688cu,
                                        0x1f83d9abu, 0x5be0cd19u}; ///< Initial hash words.
    std::array<std::byte, 64> block_{}; ///< Unprocessed suffix of the byte stream.
    std::uint64_t count_{};             ///< Number of input bytes.
};
/// @brief Compute a single digest over a byte string.
/// @param content Exact bytes including embedded zeros.
/// @return SHA-256 digest.
[[nodiscard]] Hash sha256(std::string_view content) noexcept;
/// @brief Format a digest for logs or metadata.
/// @param hash Binary hash value.
/// @return Exactly 64 lowercase hexadecimal characters.
[[nodiscard]] std::string hex(const Hash& hash);
} // namespace conjkit::digest
