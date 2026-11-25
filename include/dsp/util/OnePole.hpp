#pragma once

#include <cmath>

namespace dsp {

/// One-pole glide from current toward target.
///
/// next() applies current += (target - current) * coeff. coeff is 1 by default, so the first
/// step reaches the target. The value settles exponentially and does not jump to the target
/// while coeff is below 1.
struct OnePole {
    double current = 0.0; ///< Value returned by the latest next().
    double target = 0.0;
    double coeff = 1.0; ///< Blend per next(). 0 holds current, 1 reaches the target in one step.

    /// Sets coeff from a time constant in seconds.
    ///
    /// Each next() stands for step_samples audio samples, so the glide stays on that time
    /// constant when next() is called less often than every sample. A non-positive seconds or
    /// sample_rate snaps: coeff becomes 1.
    /// @param step_samples Audio samples represented by one next(). Use a positive value.
    void setTime(double seconds, double sample_rate, int step_samples) {
        if (seconds <= 0.0 || sample_rate <= 0.0) {
            coeff = 1.0;
            return;
        }
        coeff = 1.0 - std::exp(-static_cast<double>(step_samples) / (seconds * sample_rate));
    }

    /// Moves current one step toward target and returns it.
    double next() {
        current += (target - current) * coeff;
        return current;
    }
};

} // namespace dsp
