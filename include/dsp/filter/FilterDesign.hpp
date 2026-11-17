#pragma once

#include "dsp/filter/FilterChain.hpp"
#include <dsp/filter/Biquad.hpp>

namespace filter {
    struct BiquadCoefficients {
        std::array<double, 3> b{};
        std::array<double, 3> a{};
    };

    // First order functions
    BiquadCoefficients firstOrderLowpassCoeffs(double sample_rate, double cutoff_frequency);
    BiquadCoefficients firstOrderHighpassCoeffs(double sample_rate, double cutoff_frequency);

    Biquad firstOrderLowpass(double sample_rate, double cutoff_frequency);
    Biquad firstOrderHighpass(double sample_rate, double cutoff_frequency);

    // Butterworth filters
    FilterChain butterworthLowpass(double sample_rate, double cutoff_frequency, int order);
    FilterChain butterworthHighpass(double sample_rate, double cutoff_frequency, int order);

    // Public functions that return only the coefficients
    BiquadCoefficients lowpassCoeffs(double sample_rate, double cutoff_frequency, double q);
    BiquadCoefficients highpassCoeffs(double sample_rate, double cutoff_frequency, double q);
    BiquadCoefficients bandpassCoeffs(double sample_rate, double cutoff_frequency, double q);
    BiquadCoefficients allpassCoeffs(double sample_rate, double cutoff_frequency, double q);
    BiquadCoefficients notchCoeffs(double sample_rate, double cutoff_frequency, double q);
    BiquadCoefficients peakingCoeffs(double sample_rate, double cutoff_frequency, double q, double db_gain);
    BiquadCoefficients lowshelfCoeffs(double sample_rate, double cutoff_frequency, double q, double db_gain);
    BiquadCoefficients highshelfCoeffs(double sample_rate, double cutoff_frequency, double q, double db_gain);

    // Convenient public functions that return a Biquad object
    Biquad lowpass(double sample_rate, double cutoff_frequency, double q);
    Biquad highpass(double sample_rate, double cutoff_frequency, double q);
    Biquad bandpass(double sample_rate, double cutoff_frequency, double q);
    Biquad allpass(double sample_rate, double cutoff_frequency, double q);
    Biquad notch(double sample_rate, double cutoff_frequency, double q);
    Biquad peaking(double sample_rate, double cutoff_frequency, double q, double db_gain);
    Biquad lowshelf(double sample_rate, double cutoff_frequency, double q, double db_gain);
    Biquad highshelf(double sample_rate, double cutoff_frequency, double q, double db_gain);
}


