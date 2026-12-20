/**
 * @file orbital_inventory.hpp
 * @brief Canonical bounded catalog identities and full pair-range traversal.
 * @author Watson
 */
#pragma once

#include <conjkit/orbital_fleet.hpp>
#include <bit>

namespace conjkit::orbital_fleet::detail {
/// @brief Encode reproducible widths and byte order, independent of processor layout.
/// @tparam Stream SHA-256 state or canonical byte collector.
template <class Stream> struct Encoder {
    Stream state{}; ///< Destination of canonical binary fields.

    /// @brief Begin a separate, versioned record type.
    /// @param domain Version tag and field-order namespace.
    explicit Encoder(std::string_view domain) { state.update(std::as_bytes(std::span(domain))); }
    /// @brief Add a fixed-size digest.
    /// @param value Raw SHA-256 bytes.
    void append(const digest::Hash& value) { state.update(std::as_bytes(std::span(value))); }
    /// @brief Append a big-endian integer or enumeration of known width.
    /// @tparam T Integral or enumeration type.
    /// @param value Field encoded modulo 2^64.
    template <class T> void word(T value) {
        static_assert(sizeof(T) <= sizeof(std::uint64_t));
        const auto bits = static_cast<std::uint64_t>(value);
        std::array<std::byte, 8> bytes{};
        for (unsigned i = 0; i < 8; ++i)
            bytes[i] = static_cast<std::byte>((bits >> (56 - 8 * i)) & 255u);
        state.update(bytes);
    }
    /// @brief Preserve signed zero and all binary64 payload bits.
    /// @param value Numeric input or output.
    void number(double value) { word(std::bit_cast<std::uint64_t>(value)); }
    /// @brief Emit each vector or quaternion component in the original order.
    /// @param v Components.
    void vector(std::span<const double> v) {
        for (double x : v)
            number(x);
    }
};

/// @brief Streaming digest of canonical binary fields.
using Writer = Encoder<digest::Sha256>;

/// @brief A known contact somewhere cannot excuse a work-limited unresolved time interval.
/// @param study Completed geometric study.
/// @return True when every unresolved contact cell reached the requested localization tolerance.
inline bool localized(const Study& study) noexcept {
    for (const auto& pair : study.pairs)
        for (const auto& cell : pair.detail.cells)
            if (cell.occupancy == screen::Occupancy::unresolved &&
                cell.stop != schedule::Stop::tolerance)
                return false;
    return true;
}

/// @brief Validated traversal metadata shared with partitioned evaluation.
struct Inventory {
    std::size_t pairs;                ///< Number of complete pair timelines.
    std::optional<std::size_t> focus; ///< Source index of a selected primary.
    digest::Hash snapshot; ///< Immutable request identity, independent of traversal mode.
};

/// @brief Check input structure, numerical environment and pair-slab count.
/// @param plan Frozen trajectories and associated profile.
/// @return Traversal metadata or an error before evaluating any pair.
std::expected<Inventory, Failure> inventory(const Plan& plan);

/// @brief Locate the two source indices corresponding to an ordered pair ordinal.
/// @param catalog Validated traversal metadata.
/// @param n Number of sources.
/// @param ordinal Pair index below the inventory size.
/// @return Primary and secondary source offsets.
std::pair<std::size_t, std::size_t> locate(const Inventory& catalog, std::size_t n,
                                           std::size_t ordinal);

/// @brief Evaluate a nonempty, validated range of full pair timelines.
/// @param plan Entire catalog and profile.
/// @param inventory Corresponding validation and order information.
/// @param first Initial ordinal.
/// @param end Exclusive upper ordinal.
/// @param mode Traversal and screening method.
/// @return Detailed range audit or structural error.
std::expected<Study, Failure> range(const Plan& plan, const Inventory& inventory, std::size_t first,
                                    std::size_t end, Mode mode);
} // namespace conjkit::orbital_fleet::detail
