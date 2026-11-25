#pragma once

#include "dsp/filter/Biquad.hpp"

#include <array>
#include <span>
#include <vector>

/// @note Not relevant for the ParametricEQ right now, but can be used for chaining Biquads (Maybe
/// removed or updated in a later version)
class FilterChain {
public:
    void add(Biquad stage);
    void add(FilterChain other);
    void reset();

    double processSample(double sample);
    void process(std::span<const double> input_signal, std::span<double> output_signal);

    void setCoefficients(size_t index, std::array<double, 3> b, std::array<double, 3> a);

private:
    std::vector<Biquad> stages_;
};
