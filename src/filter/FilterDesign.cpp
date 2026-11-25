#include "dsp/filter/Biquad.hpp"
#include "dsp/filter/FilterChain.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <dsp/filter/FilterDesign.hpp>
#include <numbers>
#include <stdexcept>

namespace {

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

    if (!std::isfinite(cutoff_frequency) || cutoff_frequency <= 0.0 ||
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

filter::BiquadCoefficients calculateCoefficients(filter::FilterType filter_type,
                                                 double sample_rate,
                                                 double cutoff_frequency,
                                                 double q,
                                                 double db_gain = 0.0) {
    filter::BiquadCoefficients coefficients {};

    // w0 = angular frequency
    const double w0 = calculateAngularFrequency(sample_rate, cutoff_frequency);
    const double alpha = calculateAlpha(w0, q);
    const double cos_w0 = std::cos(w0);

    // A only needed for peaking, lowshelf and highshelf
    const double A = std::pow(10, db_gain / 40);

    switch (filter_type) {
    case filter::FilterType::Lowpass:
        coefficients.b[0] = (1 - cos_w0) / 2;
        coefficients.b[1] = 1 - cos_w0;
        coefficients.b[2] = (1 - cos_w0) / 2;
        coefficients.a[0] = 1 + alpha;
        coefficients.a[1] = -2 * cos_w0;
        coefficients.a[2] = 1 - alpha;
        break;

    case filter::FilterType::Highpass:
        coefficients.b[0] = (1 + cos_w0) / 2;
        coefficients.b[1] = -(1 + cos_w0);
        coefficients.b[2] = (1 + cos_w0) / 2;
        coefficients.a[0] = 1 + alpha;
        coefficients.a[1] = -2 * cos_w0;
        coefficients.a[2] = 1 - alpha;
        break;

    case filter::FilterType::Bandpass:
        coefficients.b[0] = alpha;
        coefficients.b[1] = 0;
        coefficients.b[2] = -alpha;
        coefficients.a[0] = 1 + alpha;
        coefficients.a[1] = -2 * cos_w0;
        coefficients.a[2] = 1 - alpha;
        break;

    case filter::FilterType::Allpass:
        coefficients.b[0] = 1 - alpha;
        coefficients.b[1] = -2 * cos_w0;
        coefficients.b[2] = 1 + alpha;
        coefficients.a[0] = 1 + alpha;
        coefficients.a[1] = -2 * cos_w0;
        coefficients.a[2] = 1 - alpha;
        break;

    case filter::FilterType::Notch:
        coefficients.b[0] = 1;
        coefficients.b[1] = -2 * cos_w0;
        coefficients.b[2] = 1;
        coefficients.a[0] = 1 + alpha;
        coefficients.a[1] = -2 * cos_w0;
        coefficients.a[2] = 1 - alpha;
        break;

    case filter::FilterType::Peaking:
        coefficients.b[0] = 1 + alpha * A;
        coefficients.b[1] = -2 * cos_w0;
        coefficients.b[2] = 1 - alpha * A;
        coefficients.a[0] = 1 + (alpha / A);
        coefficients.a[1] = -2 * cos_w0;
        coefficients.a[2] = 1 - (alpha / A);
        break;

    case filter::FilterType::LowShelf:
        coefficients.b[0] = A * ((A + 1) - (A - 1) * cos_w0 + 2 * std::sqrt(A) * alpha);
        coefficients.b[1] = 2 * A * ((A - 1) - (A + 1) * cos_w0);
        coefficients.b[2] = A * ((A + 1) - (A - 1) * cos_w0 - 2 * std::sqrt(A) * alpha);
        coefficients.a[0] = (A + 1) + (A - 1) * cos_w0 + 2 * std::sqrt(A) * alpha;
        coefficients.a[1] = -2 * ((A - 1) + (A + 1) * cos_w0);
        coefficients.a[2] = (A + 1) + (A - 1) * cos_w0 - 2 * std::sqrt(A) * alpha;
        break;

    case filter::FilterType::HighShelf:
        coefficients.b[0] = A * ((A + 1) + (A - 1) * cos_w0 + 2 * std::sqrt(A) * alpha);
        coefficients.b[1] = -2 * A * ((A - 1) + (A + 1) * cos_w0);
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
} // namespace

filter::BiquadCoefficients filter::firstOrderLowpassCoeffs(double sample_rate,
                                                           double cutoff_frequency) {
    validateParameters(sample_rate, cutoff_frequency);
    const double omega = std::tan(std::numbers::pi * cutoff_frequency / sample_rate);
    const double a0 = 1.0 + omega;
    filter::BiquadCoefficients coefficients {};
    coefficients.b = {omega / a0, omega / a0, 0.0};
    coefficients.a = {1.0, (omega - 1.0) / a0, 0.0};
    return coefficients;
}

filter::BiquadCoefficients filter::firstOrderHighpassCoeffs(double sample_rate,
                                                            double cutoff_frequency) {
    validateParameters(sample_rate, cutoff_frequency);
    const double omega = std::tan(std::numbers::pi * cutoff_frequency / sample_rate);
    const double a0 = 1.0 + omega;
    filter::BiquadCoefficients coefficients {};
    coefficients.b = {1.0 / a0, -1.0 / a0, 0.0};
    coefficients.a = {1.0, (omega - 1.0) / a0, 0.0};
    return coefficients;
}

namespace {

template <typename AddStage>
void appendButterworthStages(
    filter::FilterType type, int order, double sample_rate, double frequency, AddStage add_stage) {
    if (order % 2 == 1) {
        add_stage(type == filter::FilterType::Lowpass
                      ? filter::firstOrderLowpassCoeffs(sample_rate, frequency)
                      : filter::firstOrderHighpassCoeffs(sample_rate, frequency));
    }

    const int pairs = order / 2;
    for (int i = 1; i <= pairs; ++i) {
        const double stage_q =
            1.0 / (2.0 * std::sin((2 * i - 1) * std::numbers::pi / (2.0 * order)));
        add_stage(filter::biquadCoeffs(type, sample_rate, frequency, stage_q));
    }
}

} // namespace

FilterChain filter::butterworthLowpass(double sample_rate, double cutoff_frequency, int order) {
    validateParameters(sample_rate, cutoff_frequency, order);
    FilterChain fc {};
    appendButterworthStages(FilterType::Lowpass,
                            order,
                            sample_rate,
                            cutoff_frequency,
                            [&](const BiquadCoefficients& coefficients) {
                                fc.add(Biquad(coefficients.b, coefficients.a));
                            });
    return fc;
}

FilterChain filter::butterworthHighpass(double sample_rate, double cutoff_frequency, int order) {
    validateParameters(sample_rate, cutoff_frequency, order);
    FilterChain fc {};
    appendButterworthStages(FilterType::Highpass,
                            order,
                            sample_rate,
                            cutoff_frequency,
                            [&](const BiquadCoefficients& coefficients) {
                                fc.add(Biquad(coefficients.b, coefficients.a));
                            });
    return fc;
}

Biquad filter::firstOrderLowpass(double sample_rate, double cutoff_frequency) {
    BiquadCoefficients coefficients = firstOrderLowpassCoeffs(sample_rate, cutoff_frequency);
    return Biquad(coefficients.b, coefficients.a);
}

Biquad filter::firstOrderHighpass(double sample_rate, double cutoff_frequency) {
    BiquadCoefficients coefficients = firstOrderHighpassCoeffs(sample_rate, cutoff_frequency);
    return Biquad(coefficients.b, coefficients.a);
}

filter::BiquadCoefficients filter::biquadCoeffs(
    FilterType type, double sample_rate, double cutoff_frequency, double q, double db_gain) {
    validateParameters(sample_rate, cutoff_frequency, q, db_gain);
    return calculateCoefficients(type, sample_rate, cutoff_frequency, q, db_gain);
}

Biquad filter::biquad(
    FilterType type, double sample_rate, double cutoff_frequency, double q, double db_gain) {
    const BiquadCoefficients coefficients =
        biquadCoeffs(type, sample_rate, cutoff_frequency, q, db_gain);
    return Biquad(coefficients.b, coefficients.a);
}

filter::DesignedBand filter::designBand(
    FilterType type, int order, double sample_rate, double frequency, double q, double db_gain) {
    DesignedBand designed {};
    const int max_order = static_cast<int>(designed.stages.size()) * 2;
    if (order < 1 || order > max_order) {
        throw std::invalid_argument("Invalid filter order.");
    }

    const bool is_cutoff = type == FilterType::Lowpass || type == FilterType::Highpass;
    if (!is_cutoff) {
        designed.stages[0] = biquadCoeffs(type, sample_rate, frequency, q, db_gain);
        designed.stage_count = 1;
        return designed;
    }

    int stage = 0;
    appendButterworthStages(
        type, order, sample_rate, frequency, [&](const BiquadCoefficients& coefficients) {
            designed.stages[static_cast<std::size_t>(stage)] = coefficients;
            ++stage;
        });
    designed.stage_count = stage;
    return designed;
}
