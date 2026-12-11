#pragma once

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace toxal::io::detail {

// CRC-64/ECMA-182: non-reflected, init=0, xorout=0. Slice s is the
// ordinary single-byte contribution advanced by s zero bytes.
consteval auto make_checkpoint_crc_slices() {
    std::array<std::array<std::uint64_t,256>,8> slices{};
    for (std::size_t i=0; i<slices[0].size(); ++i) {
        auto word=static_cast<std::uint64_t>(i) << 56U;
        for (unsigned bit=0; bit<8U; ++bit) {
            word=(word << 1U) ^ ((word >> 63U) ? 0x42F0E1EBA9EA3693ULL : 0ULL);
        }
        slices[0][i]=word;
    }
    for (std::size_t slice=1;slice<slices.size();++slice) {
        for (std::size_t i=0;i<slices[slice].size();++i) {
            const auto prev=slices[slice-1U][i];
            slices[slice][i]=slices[0][prev >> 56U] ^ (prev << 8U);
        }
    }
    return slices;
}

inline constexpr auto checkpoint_crc_slices=make_checkpoint_crc_slices();
static_assert(sizeof(double)==sizeof(std::uint64_t) && std::numeric_limits<double>::is_iec559);
static_assert(sizeof(std::size_t)<=sizeof(std::uint64_t));

[[nodiscard]] constexpr std::uint64_t checkpoint_reverse_bytes(std::uint64_t word) noexcept {
    // C++20 equivalent of byteswap, independent of host byte order.
    word=((word&0x00ff00ff00ff00ffULL)<<8U) | ((word>>8U)&0x00ff00ff00ff00ffULL);
    word=((word&0x0000ffff0000ffffULL)<<16U) | ((word>>16U)&0x0000ffff0000ffffULL);
    return (word<<32U) | (word>>32U);
}

class CheckpointCrc64 {
public:
    void add_word(std::uint64_t word) noexcept {
        // The format feeds each word low-byte-first. Mirror that order
        // onto the non-reflected register before combining the 8 slices.
        const auto mix=crc_^checkpoint_reverse_bytes(word);
        crc_=checkpoint_crc_slices[7][static_cast<std::uint8_t>(mix>>56U)] ^
             checkpoint_crc_slices[6][static_cast<std::uint8_t>(mix>>48U)] ^
             checkpoint_crc_slices[5][static_cast<std::uint8_t>(mix>>40U)] ^
             checkpoint_crc_slices[4][static_cast<std::uint8_t>(mix>>32U)] ^
             checkpoint_crc_slices[3][static_cast<std::uint8_t>(mix>>24U)] ^
             checkpoint_crc_slices[2][static_cast<std::uint8_t>(mix>>16U)] ^
             checkpoint_crc_slices[1][static_cast<std::uint8_t>(mix>>8U)] ^
             checkpoint_crc_slices[0][static_cast<std::uint8_t>(mix)];
    }
    void add_double(double value) noexcept { add_word(std::bit_cast<std::uint64_t>(value)); }
    [[nodiscard]] std::uint64_t value() const noexcept { return crc_; }
private:
    std::uint64_t crc_{};
};

} // namespace toxal::io::detail
