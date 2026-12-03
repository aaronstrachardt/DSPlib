#pragma once

#include "../filter/FilterDesign.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <span>

namespace dsp {

/// Cascade magnitude in dB. |H|² is a quadratic in cos(ω), so each frequency needs one cosine.
/// An empty cascade is 0 dB.
[[nodiscard]] inline double cascadeMagnitudeDb(std::span<const filter::BiquadCoefficients> sections,
                                               double freqHz,
                                               double sampleRate) noexcept {
    if (sections.empty()) {
        return 0.0;
    }

    const double c = std::cos(2.0 * std::numbers::pi * freqHz / sampleRate);
    const double c2 = c * c;
    const auto power = [c, c2](const auto& k) {
        return (k[0] * k[0] + k[1] * k[1] + k[2] * k[2] - 2.0 * k[0] * k[2]) +
               2.0 * (k[0] * k[1] + k[1] * k[2]) * c + 4.0 * k[0] * k[2] * c2;
    };

    double totalDb = 0.0;
    for (const auto& section : sections) {
        const double magSq = power(section.b) / std::max(power(section.a), 1e-30);
        totalDb += 10.0 * std::log10(std::max(magSq, 1e-30));
    }
    return totalDb;
}

} // namespace dsp
