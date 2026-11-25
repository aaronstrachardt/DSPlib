#pragma once

#include "dsp/filter/Biquad.hpp"
#include "dsp/filter/FilterDesign.hpp"
#include "dsp/util/OnePole.hpp"

#include <array>
#include <cstddef>
#include <span>

/// Eight-band parametric EQ.
///
/// Each band is a cascade of at most four biquads, designed by filter::designBand(). Bands run
/// in series. A bypassed band is skipped. Band parameters use the units and limits of
/// designBand(): hertz, RBJ Q, and decibels. The processing path does not allocate.
///
/// Frequency, Q, and gain glide toward new targets when the smoothing time is positive.
/// Frequency glides in octaves. Coefficients are redesigned every 32 samples along that glide.
///
/// @tparam Sample Floating-point sample type. The explicit instantiations are float and double.
template <typename Sample>
class ParametricEQ {
public:
    /// One band. Defaults to a bypassed peaking filter at 1 kHz, order 2, Q 0.707, 0 dB.
    struct Band {
        filter::FilterType filter_type = filter::FilterType::Peaking;
        int order = 2;                    ///< 1 to 8. See filter::designBand().
        double cutoff_frequency = 1000.0; ///< Hertz.
        double q = 0.707;
        double db_gain = 0.0;
        bool bypassed = true;
    };

    static constexpr std::size_t NumBands = 8;
    static constexpr std::size_t MaxStagesPerBand = 4;

    /// Designs every band at sample_rate and clears the delay state.
    explicit ParametricEQ(double sample_rate = 44100.0);

    /// Redesigns every band at the new rate and clears the delay state.
    /// @throws std::invalid_argument A band cannot be redesigned at this rate.
    void setSampleRate(double sample_rate);

    /// Replaces one band.
    ///
    /// With smoothing off, frequency, Q, and gain take effect immediately. With smoothing on,
    /// those three glide from their current values. A change of type or order clears that band's
    /// delay state. A thrown exception leaves the previous band in place.
    ///
    /// @param index Band index, from 0 to NumBands - 1.
    /// @throws std::out_of_range index is out of range.
    /// @throws std::invalid_argument The band fails the checks in filter::designBand().
    void setBand(std::size_t index, const Band& band);

    /// Sets the glide time for frequency, Q, and gain.
    ///
    /// A non-positive value disables smoothing and snaps those parameters to their targets
    /// without clearing the delay state.
    void setSmoothingTime(double seconds);

    /// Filters one sample through the active bands, in series.
    Sample processSample(Sample sample);

    /// Filters a block into output.
    ///
    /// input and output must have the same size. A debug build asserts that. A release build
    /// processes min(input.size(), output.size()) samples and leaves any extra output samples
    /// unchanged.
    void process(std::span<const Sample> input, std::span<Sample> output);

private:
    static constexpr int kDesignInterval = 32;

    void configureSmoothers();
    void snapSmoother(std::size_t index);
    void updateBand(std::size_t index, bool reset_stages);
    void applyDesigned(std::size_t index, const filter::DesignedBand& designed, bool reset_stages);
    void advanceSmoothers();

    double sample_rate_;
    double smoothing_seconds_ = 0.0;
    int samples_until_design_ = kDesignInterval;
    std::array<Band, NumBands> bands_ {};
    std::array<std::array<BiquadT<Sample>, MaxStagesPerBand>, NumBands> stages_ {};
    std::array<int, NumBands> stage_count_ {};
    std::array<dsp::OnePole, NumBands> frequency_ {};
    std::array<dsp::OnePole, NumBands> q_ {};
    std::array<dsp::OnePole, NumBands> gain_ {};
};
