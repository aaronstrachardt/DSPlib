#pragma once

#include "dsp/filter/FilterChain.hpp"

#include <dsp/filter/Biquad.hpp>

/// Biquad coefficient and filter factories (RBJ Audio EQ Cookbook, plus Butterworth cascades).
///
/// Sample rate and frequencies are in hertz. Q is the cookbook quality factor: a larger Q is a
/// narrower band. Shelves use this Q, not the shelf slope S. Gain is in decibels and may be
/// negative.
///
/// Functions throw std::invalid_argument unless the sample rate is finite and positive and the
/// frequency is finite, positive, and below Nyquist. A Q argument must be finite and positive. A
/// dB-gain argument must be finite. Order limits are stated on each function.
///
/// Coefficients are ordered b0, b1, b2 and a0, a1, a2, with a0 normalized to 1.
namespace filter {

/// Supported filter responses.
enum class FilterType { Lowpass, Highpass, Bandpass, Notch, Peaking, LowShelf, HighShelf, Allpass };

/// One normalized biquad (a0 = 1).
struct BiquadCoefficients {
    std::array<double, 3> b {}; ///< b0, b1, b2
    std::array<double, 3> a {}; ///< a0, a1, a2
};

/// Cascaded biquad stages. Only the first stage_count entries are valid.
struct DesignedBand {
    std::array<BiquadCoefficients, 4> stages {};
    int stage_count = 0;
};

/// Designs one band as cascaded biquads.
///
/// Lowpass and highpass are a Butterworth cascade of the requested order. An odd order starts
/// with one first-order stage; Q is computed per second-order stage and the q argument is ignored.
/// Every other type is a single second-order section. order is then only range-checked.
///
/// @param frequency Cutoff (lowpass, highpass), center (bandpass, notch, peaking, allpass), or
/// shelf corner, in hertz.
/// @param q Quality factor. Ignored for lowpass and highpass.
/// @param db_gain Gain in decibels. Used by peaking and both shelves.
/// @param order Order from 1 to 8 (at most four biquad stages).
/// @throws std::invalid_argument Invalid sample rate, frequency, Q, gain, or order.
DesignedBand designBand(FilterType type,
                        int order,
                        double sample_rate,
                        double frequency,
                        double q,
                        double db_gain = 0.0);

/// @name First-order filters
/// Bilinear-transform sections. b2 and a2 are 0.
/// @{

/// First-order lowpass coefficients.
/// @throws std::invalid_argument Invalid sample rate or cutoff.
BiquadCoefficients firstOrderLowpassCoeffs(double sample_rate, double cutoff_frequency);

/// First-order highpass coefficients.
/// @throws std::invalid_argument Invalid sample rate or cutoff.
BiquadCoefficients firstOrderHighpassCoeffs(double sample_rate, double cutoff_frequency);

/// First-order lowpass biquad. Coefficients match firstOrderLowpassCoeffs().
Biquad firstOrderLowpass(double sample_rate, double cutoff_frequency);

/// First-order highpass biquad. Coefficients match firstOrderHighpassCoeffs().
Biquad firstOrderHighpass(double sample_rate, double cutoff_frequency);

/// @}

/// @name Butterworth cascades
/// Cascaded first- and second-order Butterworth sections. An odd order includes one first-order
/// stage. Q of each second-order stage is set by the pole position.
/// @{

/// Butterworth lowpass.
/// @param order Order of at least 1.
/// @throws std::invalid_argument Invalid sample rate, cutoff, or order.
FilterChain butterworthLowpass(double sample_rate, double cutoff_frequency, int order);

/// Butterworth highpass.
/// @param order Order of at least 1.
/// @throws std::invalid_argument Invalid sample rate, cutoff, or order.
FilterChain butterworthHighpass(double sample_rate, double cutoff_frequency, int order);

/// @}

/// Second-order RBJ coefficients for one section.
///
/// The frequency is the cutoff for lowpass and highpass, the center frequency for bandpass,
/// notch, peaking, and allpass, and the shelf corner otherwise. Bandpass uses constant skirt
/// gain, so the peak at the center equals Q. db_gain affects only peaking and the shelves; Q and
/// db_gain are still validated for every type. The given Q is always used.
///
/// First-order sections and Butterworth cascades come from designBand() and the Butterworth
/// functions.
///
/// @throws std::invalid_argument Invalid sample rate, frequency, Q, or gain.
BiquadCoefficients biquadCoeffs(
    FilterType type, double sample_rate, double cutoff_frequency, double q, double db_gain = 0.0);

/// Initialized Biquad for the section from biquadCoeffs().
/// @throws std::invalid_argument Invalid sample rate, frequency, Q, or gain.
Biquad biquad(
    FilterType type, double sample_rate, double cutoff_frequency, double q, double db_gain = 0.0);
} // namespace filter
