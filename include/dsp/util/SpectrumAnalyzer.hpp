#pragma once

#include "FFT.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <span>

namespace dsp {

template <std::size_t FFTSize = 2048>
class SpectrumAnalyzer {
    static_assert((FFTSize & (FFTSize - 1)) == 0, "FFTSize must be a power of two");

public:
    static constexpr std::size_t numBins = FFTSize / 2;

    SpectrumAnalyzer() noexcept {
        for (std::size_t n = 0; n < FFTSize; ++n) {
            const double phase = (2.0 * std::numbers::pi * static_cast<double>(n)) /
                                 static_cast<double>(FFTSize - 1);
            window_[n] = static_cast<float>(0.5 * (1.0 - std::cos(phase)));
        }
        magnitudesDb_.fill(-100.0f);
    }

    void processFrame(std::span<const float, FFTSize> samples,
                      float releaseCoeff = 0.85f) noexcept {
        for (std::size_t i = 0; i < FFTSize; ++i) {
            fftBuffer_[i] = {static_cast<double>(samples[i] * window_[i]), 0.0};
        }

        dsp::FFT(fftBuffer_, scratch_);

        constexpr double scale = 4.0 / static_cast<double>(FFTSize);
        for (std::size_t k = 0; k < numBins; ++k) {
            const double mag = std::abs(fftBuffer_[k]) * scale;
            const float targetDb = static_cast<float>(20.0 * std::log10(std::max(mag, 1e-6)));

            if (targetDb > magnitudesDb_[k]) {
                magnitudesDb_[k] = targetDb;
            } else {
                magnitudesDb_[k] =
                    releaseCoeff * magnitudesDb_[k] + (1.0f - releaseCoeff) * targetDb;
            }
        }
    }

    [[nodiscard]] std::span<const float, numBins> getMagnitudesDb() const noexcept {
        return magnitudesDb_;
    }

private:
    std::array<float, FFTSize> window_ {};
    std::array<std::complex<double>, FFTSize> fftBuffer_ {};
    std::array<std::complex<double>, FFTSize> scratch_ {};
    std::array<float, numBins> magnitudesDb_ {};
};

} // namespace dsp
