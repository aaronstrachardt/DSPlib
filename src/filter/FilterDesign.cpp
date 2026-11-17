#include "dsp/filter/Biquad.hpp"
#include "dsp/filter/FilterChain.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <dsp/filter/FilterDesign.hpp>
#include <numbers>
#include <stdexcept>

namespace {
    enum class FilterType {
        Lowpass,
        Highpass,
        Bandpass,
        Notch,
        Peaking,
        LowShelf,
        HighShelf,
        Allpass
    };

    double calculateAngularFrequency(double sample_rate, double frequency) {
        return 2.0 * std::numbers::pi * frequency / sample_rate;
    }

    double calculateAlpha(double angular_frequency, double q) {
        return std::sin(angular_frequency) / (2 * q); 
    }

    void normalizeCoefficients(std::array<double, 3>& coefficients, double normalization_value) {
        for (std::size_t i = 0; i < coefficients.size(); i++) {
            coefficients[i] /= normalization_value; 
        }
    }

    void validateParameters(double sample_rate, double cutoff_frequency) {
        if (!std::isfinite(sample_rate) || sample_rate <= 0.0) {
            throw std::invalid_argument("Invalid sample rate.");
        }
    
        if (!std::isfinite(cutoff_frequency) ||
            cutoff_frequency <= 0.0 ||
            cutoff_frequency >= sample_rate / 2.0) {
            throw std::invalid_argument("Invalid cutoff frequency.");
        }
    }

    void validateParameters(double sample_rate, double cutoff_frequency, double q) {
        validateParameters(sample_rate, cutoff_frequency);
    
        if (!std::isfinite(q) || q <= 0.0) {
            throw std::invalid_argument("Invalid Q value.");
        }
    }

    void validateParameters(double sample_rate, double cutoff_frequency, double q, double db_gain) {
        validateParameters(sample_rate, cutoff_frequency, q);

        if (!std::isfinite(db_gain)) {
            throw std::invalid_argument("Invalid dB gain.");
        }
    }

    void validateParameters(double sample_rate, double cutoff_frequency, int order) {
        validateParameters(sample_rate, cutoff_frequency);
        if (order < 1) {
            throw std::invalid_argument("Invalid order.");
        }
    }

    filter::BiquadCoefficients calculateCoefficients(FilterType filter_type, double sample_rate, double cutoff_frequency, double q, double db_gain = 0.0) {
        filter::BiquadCoefficients coefficients{};
        
        // w0 = angular frequency
        const double w0 = calculateAngularFrequency(sample_rate, cutoff_frequency);
        const double alpha = calculateAlpha(w0, q);
        const double cos_w0 = std::cos(w0);

        // A only needed for peaking, lowshelf and highshelf
        const double A = std::pow(10,db_gain / 40);

        switch (filter_type) {
            case FilterType::Lowpass:
                coefficients.b[0] = (1 - cos_w0) / 2;
                coefficients.b[1] = 1 - cos_w0;
                coefficients.b[2] = (1 - cos_w0) / 2;
                coefficients.a[0] = 1 + alpha;
                coefficients.a[1] = -2 * cos_w0;
                coefficients.a[2] = 1 - alpha;
                break;

            case FilterType::Highpass:
                coefficients.b[0] = (1 + cos_w0) / 2;
                coefficients.b[1] = -(1 + cos_w0);
                coefficients.b[2] = (1 + cos_w0) / 2;
                coefficients.a[0] = 1 + alpha;
                coefficients.a[1] = -2 * cos_w0;
                coefficients.a[2] = 1 - alpha;
                break;

            case FilterType::Bandpass:
                coefficients.b[0] = alpha;
                coefficients.b[1] = 0;
                coefficients.b[2] = - alpha;
                coefficients.a[0] = 1 + alpha;
                coefficients.a[1] = -2 * cos_w0;
                coefficients.a[2] = 1 - alpha;
                break;

            case FilterType::Allpass:
                coefficients.b[0] = 1 - alpha;
                coefficients.b[1] = - 2 * cos_w0;
                coefficients.b[2] = 1 + alpha;
                coefficients.a[0] = 1 + alpha;
                coefficients.a[1] = -2 * cos_w0;
                coefficients.a[2] = 1 - alpha;
                break;

            case FilterType::Notch:
                coefficients.b[0] = 1;
                coefficients.b[1] = - 2 * cos_w0;
                coefficients.b[2] = 1;
                coefficients.a[0] = 1 + alpha;
                coefficients.a[1] = -2 * cos_w0;
                coefficients.a[2] = 1 - alpha;
                break;

            case FilterType::Peaking:
                coefficients.b[0] = 1 + alpha * A;
                coefficients.b[1] = - 2 * cos_w0;
                coefficients.b[2] = 1 - alpha * A;
                coefficients.a[0] = 1 + (alpha / A);
                coefficients.a[1] = -2 * cos_w0;
                coefficients.a[2] = 1 - (alpha / A);
                break;

            case FilterType::LowShelf:
                coefficients.b[0] = A * ((A + 1) - (A - 1) * cos_w0 + 2 * std::sqrt(A) * alpha);
                coefficients.b[1] = 2 * A * ((A - 1) - (A + 1) * cos_w0);
                coefficients.b[2] = A * ((A + 1) - (A - 1) * cos_w0 - 2 * std::sqrt(A) * alpha);
                coefficients.a[0] = (A + 1) + (A - 1) * cos_w0 + 2 * std::sqrt(A) * alpha;
                coefficients.a[1] = - 2 * ((A - 1) + (A + 1) * cos_w0);
                coefficients.a[2] = (A + 1) + (A - 1) * cos_w0 - 2 * std::sqrt(A) * alpha;
                break;

            case FilterType::HighShelf:
                coefficients.b[0] = A * ((A + 1) + (A - 1) * cos_w0 + 2 * std::sqrt(A) * alpha);
                coefficients.b[1] = - 2 * A * ((A - 1) + (A + 1) * cos_w0);
                coefficients.b[2] = A * ((A + 1) + (A - 1) * cos_w0 - 2 * std::sqrt(A) * alpha);
                coefficients.a[0] = (A + 1) - (A - 1) * cos_w0 + 2 * std::sqrt(A) * alpha;
                coefficients.a[1] = 2 * ((A - 1) - (A + 1) * cos_w0);
                coefficients.a[2] = (A + 1) - (A - 1) * cos_w0 - 2 * std::sqrt(A) * alpha;
                break;
        }

        const double a0 = coefficients.a[0];
        normalizeCoefficients(coefficients.b, a0);
        normalizeCoefficients(coefficients.a, a0);

        return coefficients;
    }
}

filter::BiquadCoefficients filter::lowpassCoeffs(double sample_rate, double cutoff_frequency, double q) {
    validateParameters(sample_rate, cutoff_frequency, q);
    return calculateCoefficients(FilterType::Lowpass, sample_rate, cutoff_frequency, q);
}

filter::BiquadCoefficients filter::highpassCoeffs(double sample_rate, double cutoff_frequency, double q) {
    validateParameters(sample_rate, cutoff_frequency, q);
    return calculateCoefficients(FilterType::Highpass, sample_rate, cutoff_frequency, q);
}

filter::BiquadCoefficients filter::bandpassCoeffs(double sample_rate, double cutoff_frequency, double q) {
    validateParameters(sample_rate, cutoff_frequency, q);
    return calculateCoefficients(FilterType::Bandpass, sample_rate, cutoff_frequency, q);
}

filter::BiquadCoefficients filter::allpassCoeffs(double sample_rate, double cutoff_frequency, double q) {
    validateParameters(sample_rate, cutoff_frequency, q);
    return calculateCoefficients(FilterType::Allpass, sample_rate, cutoff_frequency, q);
}

filter::BiquadCoefficients filter::notchCoeffs(double sample_rate, double cutoff_frequency, double q) {
    validateParameters(sample_rate, cutoff_frequency, q);
    return calculateCoefficients(FilterType::Notch, sample_rate, cutoff_frequency, q);
}

filter::BiquadCoefficients filter::peakingCoeffs(double sample_rate, double cutoff_frequency, double q, double db_gain) {
    validateParameters(sample_rate, cutoff_frequency, q, db_gain);
    return calculateCoefficients(FilterType::Peaking, sample_rate, cutoff_frequency, q, db_gain);
}

filter::BiquadCoefficients filter::lowshelfCoeffs(double sample_rate, double cutoff_frequency, double q, double db_gain) {
    validateParameters(sample_rate, cutoff_frequency, q, db_gain);
    return calculateCoefficients(FilterType::LowShelf, sample_rate, cutoff_frequency, q, db_gain);
}

filter::BiquadCoefficients filter::highshelfCoeffs(double sample_rate, double cutoff_frequency, double q, double db_gain) {
    validateParameters(sample_rate, cutoff_frequency, q, db_gain);
    return calculateCoefficients(FilterType::HighShelf, sample_rate, cutoff_frequency, q, db_gain);
}

filter::BiquadCoefficients filter::firstOrderLowpassCoeffs(double sample_rate, double cutoff_frequency) {
    validateParameters(sample_rate, cutoff_frequency);
    const double omega = std::tan(std::numbers::pi * cutoff_frequency / sample_rate);
    const double a0 = 1.0 + omega;
    filter::BiquadCoefficients coefficients{};
    coefficients.b = { omega / a0,  omega / a0, 0.0 };
    coefficients.a = { 1.0,        (omega - 1.0) / a0, 0.0 };
    return coefficients;
}

filter::BiquadCoefficients filter::firstOrderHighpassCoeffs(double sample_rate, double cutoff_frequency) {
    validateParameters(sample_rate, cutoff_frequency);
    const double omega = std::tan(std::numbers::pi * cutoff_frequency / sample_rate);
    const double a0 = 1.0 + omega;
    filter::BiquadCoefficients coefficients{};
    coefficients.b = { 1.0 / a0, -1.0 / a0, 0.0 };
    coefficients.a = { 1.0,      (omega - 1.0) / a0, 0.0 };
    return coefficients;
}

FilterChain filter::butterworthLowpass(double sample_rate, double cutoff_frequency, int order) {
    validateParameters(sample_rate, cutoff_frequency, order);
    FilterChain fc{};
    double Q{};

    if (order % 2 == 1) {
        fc.add(filter::firstOrderLowpass(sample_rate, cutoff_frequency));
    }
    int num_of_pairs = order / 2;
    for (int i = 1; i <= num_of_pairs; i++) {
        Q = 1 / (2 * std::sin((2 * i - 1) * std::numbers::pi / (2 * order)));
        fc.add(filter::lowpass(sample_rate, cutoff_frequency, Q));
    }
    return fc;
}

FilterChain filter::butterworthHighpass(double sample_rate, double cutoff_frequency, int order) {
    validateParameters(sample_rate, cutoff_frequency, order);
    FilterChain fc{};
    double Q{};

    if (order % 2 == 1) {
        fc.add(filter::firstOrderHighpass(sample_rate, cutoff_frequency));
    }
    int num_of_pairs = order / 2;
    for (int i = 1; i <= num_of_pairs; i++) {
        Q = 1 / (2 * std::sin((2 * i - 1) * std::numbers::pi / (2 * order)));
        fc.add(filter::highpass(sample_rate, cutoff_frequency, Q));
    }
    return fc;
}

Biquad filter::lowpass(double sample_rate, double cutoff_frequency, double q) {
    BiquadCoefficients coefficients = lowpassCoeffs(sample_rate, cutoff_frequency, q);
    return Biquad(coefficients.b, coefficients.a);
}

Biquad filter::highpass(double sample_rate, double cutoff_frequency, double q) {
    BiquadCoefficients coefficients = highpassCoeffs(sample_rate, cutoff_frequency, q);
    return Biquad(coefficients.b, coefficients.a);
}

Biquad filter::bandpass(double sample_rate, double cutoff_frequency, double q) {
    BiquadCoefficients coefficients = bandpassCoeffs(sample_rate, cutoff_frequency, q);
    return Biquad(coefficients.b, coefficients.a);
}

Biquad filter::allpass(double sample_rate, double cutoff_frequency, double q) {
    BiquadCoefficients coefficients = allpassCoeffs(sample_rate, cutoff_frequency, q);
    return Biquad(coefficients.b, coefficients.a);
}

Biquad filter::notch(double sample_rate, double cutoff_frequency, double q) {
    BiquadCoefficients coefficients = notchCoeffs(sample_rate, cutoff_frequency, q);
    return Biquad(coefficients.b, coefficients.a);
}

Biquad filter::peaking(double sample_rate, double cutoff_frequency, double q, double db_gain) {
    BiquadCoefficients coefficients = peakingCoeffs(sample_rate, cutoff_frequency, q, db_gain);
    return Biquad(coefficients.b, coefficients.a);
}

Biquad filter::lowshelf(double sample_rate, double cutoff_frequency, double q, double db_gain) {
    BiquadCoefficients coefficients = lowshelfCoeffs(sample_rate, cutoff_frequency, q, db_gain);
    return Biquad(coefficients.b, coefficients.a);
}

Biquad filter::highshelf(double sample_rate, double cutoff_frequency, double q, double db_gain) {
    BiquadCoefficients coefficients = highshelfCoeffs(sample_rate, cutoff_frequency, q, db_gain);
    return Biquad(coefficients.b, coefficients.a);
}

Biquad filter::firstOrderLowpass(double sample_rate, double cutoff_frequency) {
    BiquadCoefficients coefficients = firstOrderLowpassCoeffs(sample_rate, cutoff_frequency);
    return Biquad(coefficients.b, coefficients.a);
}

Biquad filter::firstOrderHighpass(double sample_rate, double cutoff_frequency) {
    BiquadCoefficients coefficients = firstOrderHighpassCoeffs(sample_rate, cutoff_frequency);
    return Biquad(coefficients.b, coefficients.a); 
}