#include <array>
#include <dsp/filter/Biquad.hpp>
#include <stdexcept>
#include <span>

Biquad::Biquad(const std::array<double, 3>& b, const std::array<double, 3>& a) {
    b_ = b;
    a_ = a;
    reset();
}

void Biquad::reset() {
    x1_ = 0.0;
    x2_ = 0.0;
    y1_ = 0.0;
    y2_ = 0.0;
}

double Biquad::processSample(double sample) {
    double processed_sample = b_[0] * sample + b_[1] * x1_ + b_[2] * x2_ - a_[1] * y1_ - a_[2] * y2_;

    x2_ = x1_;
    x1_ = sample;
    y2_ = y1_;
    y1_ = processed_sample;

    return processed_sample;
}

void Biquad::process(std::span<const double> input_signal, std::span<double> output_signal) {
    if (input_signal.size() != output_signal.size()) {
        throw std::invalid_argument(
            "Input and output spans must have the same size."
        );
    }

    for (std::size_t i = 0; i < input_signal.size(); i++) {
        output_signal[i] = processSample(input_signal[i]);
    }
}

void Biquad::setCoefficients(std::array<double, 3> b, std::array<double, 3> a) {
    b_ = b;
    a_ = a;
}
