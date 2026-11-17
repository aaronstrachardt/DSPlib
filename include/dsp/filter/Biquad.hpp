#pragma once
#include <array>
#include <span>

class Biquad {
    public:
        Biquad(const std::array<double, 3>& b, const std::array<double, 3>& a);
        void reset();
        double processSample(double sample);
        void process(std::span<const double> input_signal, std::span<double> output_signal);
        void setCoefficients(std::array<double, 3> b, std::array<double, 3> a);

    private:
        std::array<double, 3> b_;
        std::array<double, 3> a_;
        double x1_;
        double x2_;
        double y1_;
        double y2_;
};