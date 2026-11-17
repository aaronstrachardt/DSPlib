#include "dsp/filter/FilterChain.hpp"
#include "dsp/filter/Biquad.hpp"
#include <array>
#include <cstddef>
#include <stdexcept>
#include <utility>

void FilterChain::add(Biquad stage) {
    stages_.push_back(std::move(stage));
}

void FilterChain::add(FilterChain other) {
    stages_.reserve(stages_.size() + other.stages_.size());
    for (auto& stage : other.stages_) {
        stages_.push_back(std::move(stage));
    }
}

void FilterChain::reset() {
    for (Biquad& stage : stages_) {
        stage.reset();
    }
}

double FilterChain::processSample(double sample) {
    double processed_sample = sample;

    for (auto& stage : stages_) {
        processed_sample = stage.processSample(processed_sample);
    }
    return processed_sample;
}

void FilterChain::process(std::span<const double> input_signal, std::span<double> output_signal) {
    if (input_signal.size() != output_signal.size()) {
        throw std::invalid_argument(
            "Input and output spans must have the same size."
        );
    }
    for (std::size_t i = 0; i < input_signal.size(); i++) {
        output_signal[i] = processSample(input_signal[i]);
    }
}

void FilterChain::setCoefficients(size_t index, std::array<double, 3> b, std::array<double, 3> a) {
    stages_.at(index).setCoefficients(b, a);
}

