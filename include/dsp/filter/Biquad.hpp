#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>

/// Direct Form I biquad.
///
/// y[n] = b0*x[n] + b1*x[n-1] + b2*x[n-2] - a1*y[n-1] - a2*y[n-2]
///
/// Pass b0, b1, b2 and a0, a1, a2 with a0 = 1. a0 is not used in the difference equation.
/// The processing path does not allocate. A non-finite output clears the delay state and
/// returns 0. A non-zero result smaller than the smallest normalized Sample is flushed to 0.
///
/// @tparam Sample Floating-point sample type, typically float or double.
template <typename Sample>
class BiquadT {
public:
    /// Pass-through: b = {1, 0, 0}, a = {1, 0, 0}, delay state cleared.
    BiquadT() : BiquadT({Sample(1), Sample(0), Sample(0)}, {Sample(1), Sample(0), Sample(0)}) {};

    /// Copies the coefficients and clears the delay state.
    /// @param b b0, b1, b2
    /// @param a a0, a1, a2, with a0 = 1
    BiquadT(const std::array<Sample, 3>& b, const std::array<Sample, 3>& a) : b_(b), a_(a) {
        reset();
    }

    /// Clears the delay state. Coefficients stay unchanged.
    void reset() { x1_ = x2_ = y1_ = y2_ = Sample(0); }

    /// Replaces the coefficients. The delay state stays unchanged.
    /// @param b b0, b1, b2
    /// @param a a0, a1, a2, with a0 = 1
    void setCoefficients(std::array<Sample, 3> b, std::array<Sample, 3> a) {
        b_ = b;
        a_ = a;
    }

    /// Filters one sample.
    Sample processSample(Sample sample) {
        Sample y = b_[0] * sample + b_[1] * x1_ + b_[2] * x2_ - a_[1] * y1_ - a_[2] * y2_;
        x2_ = x1_;
        x1_ = sample;
        y2_ = y1_;
        if (!std::isfinite(y)) {
            reset();
            return Sample(0);
        }
        if (y != Sample(0) && std::abs(y) < std::numeric_limits<Sample>::min()) {
            y = Sample(0);
        }
        y1_ = y;

        return y1_;
    }

    /// Filters a block into out.
    ///
    /// in and out must have the same size. A debug build asserts that. A release build processes
    /// min(in.size(), out.size()) samples and leaves any extra output samples unchanged.
    void process(std::span<const Sample> in, std::span<Sample> out) {
        assert(in.size() == out.size());
        const auto n = std::min(in.size(), out.size());
        for (std::size_t i = 0; i < n; i++) {
            out[i] = processSample(in[i]);
        }
    }

private:
    std::array<Sample, 3> b_;
    std::array<Sample, 3> a_;
    Sample x1_, x2_, y1_, y2_;
};

/// BiquadT specialized on double.
using Biquad = BiquadT<double>;
