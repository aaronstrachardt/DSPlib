#pragma once

#include <cassert>
#include <complex>
#include <cstddef>
#include <numbers>
#include <span>

namespace dsp {

namespace detail {
template <typename T>
void deinterleave(std::span<const T> in, std::span<T> even_out, std::span<T> odd_out) noexcept {
    const std::size_t half = in.size() / 2;
    const std::size_t rem = in.size() & 1;

    assert(even_out.size() >= half + rem);
    assert(odd_out.size() >= half);

    const T* __restrict src = in.data();
    T* __restrict dst_even = even_out.data();
    T* __restrict dst_odd = odd_out.data();

    for (std::size_t i = 0; i < half; ++i) {
        dst_even[i] = src[2 * i];
        dst_odd[i] = src[2 * i + 1];
    }
    if (rem) {
        dst_even[half] = src[in.size() - 1];
    }
}
} // namespace detail

inline void FFT(std::span<std::complex<double>> buffer,
                std::span<std::complex<double>> scratch) noexcept {

    const auto n = buffer.size();
    if (n <= 1) {
        return;
    }

    assert((n & (n - 1)) == 0);
    assert(scratch.size() >= n);

    const auto half = n / 2;
    auto even_out = scratch.subspan(0, half);
    auto odd_out = scratch.subspan(half, half);

    detail::deinterleave<std::complex<double>>(buffer, even_out, odd_out);

    FFT(even_out, buffer.subspan(0, half));
    FFT(odd_out, buffer.subspan(0, half));

    const double angleStep = -2.0 * std::numbers::pi / static_cast<double>(n);
    for (std::size_t k = 0; k < half; ++k) {
        const std::complex<double> twiddle = std::polar(1.0, angleStep * static_cast<double>(k));
        const auto t = twiddle * odd_out[k];
        buffer[k] = even_out[k] + t;
        buffer[k + half] = even_out[k] - t;
    }
}
} // namespace dsp
