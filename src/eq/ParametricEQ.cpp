#include "dsp/eq/ParametricEQ.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>

template <typename Sample>
ParametricEQ<Sample>::ParametricEQ(double sample_rate) : sample_rate_(sample_rate) {
    for (std::size_t i = 0; i < NumBands; ++i) {
        snapSmoother(i);
    }
    configureSmoothers();
    for (std::size_t i = 0; i < NumBands; ++i) {
        updateBand(i, true);
    }
}

template <typename Sample>
void ParametricEQ<Sample>::setSampleRate(double sample_rate) {
    sample_rate_ = sample_rate;
    configureSmoothers();
    for (std::size_t i = 0; i < NumBands; ++i) {
        updateBand(i, true);
    }
}

template <typename Sample>
void ParametricEQ<Sample>::setSmoothingTime(double seconds) {
    smoothing_seconds_ = seconds > 0.0 ? seconds : 0.0;
    configureSmoothers();
    if (smoothing_seconds_ > 0.0) {
        return;
    }
    for (std::size_t i = 0; i < NumBands; ++i) {
        frequency_[i].current = frequency_[i].target;
        q_[i].current = q_[i].target;
        gain_[i].current = gain_[i].target;
        updateBand(i, false);
    }
}

template <typename Sample>
void ParametricEQ<Sample>::setBand(std::size_t index, const Band& band) {
    const bool reset_stages =
        bands_.at(index).filter_type != band.filter_type || bands_.at(index).order != band.order;
    const filter::DesignedBand designed = filter::designBand(
        band.filter_type, band.order, sample_rate_, band.cutoff_frequency, band.q, band.db_gain);

    bands_[index] = band;
    frequency_[index].target = std::log2(band.cutoff_frequency);
    q_[index].target = band.q;
    gain_[index].target = band.db_gain;

    if (smoothing_seconds_ <= 0.0) {
        frequency_[index].current = frequency_[index].target;
        q_[index].current = q_[index].target;
        gain_[index].current = gain_[index].target;
        applyDesigned(index, designed, reset_stages);
        return;
    }

    samples_until_design_ = 0;
    if (reset_stages) {
        updateBand(index, true);
    }
}

template <typename Sample>
Sample ParametricEQ<Sample>::processSample(Sample sample) {
    if (smoothing_seconds_ > 0.0) {
        if (samples_until_design_ <= 0) {
            advanceSmoothers();
            samples_until_design_ = kDesignInterval;
        }
        --samples_until_design_;
    }

    for (std::size_t band = 0; band < NumBands; ++band) {
        if (bands_[band].bypassed) {
            continue;
        }
        for (int stage = 0; stage < stage_count_[band]; ++stage) {
            sample = stages_[band][static_cast<std::size_t>(stage)].processSample(sample);
        }
    }
    return sample;
}

template <typename Sample>
void ParametricEQ<Sample>::process(std::span<const Sample> input, std::span<Sample> output) {
    assert(input.size() == output.size());
    const auto n = std::min(input.size(), output.size());
    for (std::size_t i = 0; i < n; ++i) {
        output[i] = processSample(input[i]);
    }
}

template <typename Sample>
void ParametricEQ<Sample>::configureSmoothers() {
    for (dsp::OnePole& pole : frequency_) {
        pole.setTime(smoothing_seconds_, sample_rate_, kDesignInterval);
    }
    for (dsp::OnePole& pole : q_) {
        pole.setTime(smoothing_seconds_, sample_rate_, kDesignInterval);
    }
    for (dsp::OnePole& pole : gain_) {
        pole.setTime(smoothing_seconds_, sample_rate_, kDesignInterval);
    }
}

template <typename Sample>
void ParametricEQ<Sample>::snapSmoother(std::size_t index) {
    const Band& band = bands_[index];
    frequency_[index].current = std::log2(band.cutoff_frequency);
    frequency_[index].target = frequency_[index].current;
    q_[index].current = band.q;
    q_[index].target = band.q;
    gain_[index].current = band.db_gain;
    gain_[index].target = band.db_gain;
}

template <typename Sample>
void ParametricEQ<Sample>::updateBand(std::size_t index, bool reset_stages) {
    const Band& band = bands_[index];
    const filter::DesignedBand designed = filter::designBand(band.filter_type,
                                                             band.order,
                                                             sample_rate_,
                                                             std::exp2(frequency_[index].current),
                                                             q_[index].current,
                                                             gain_[index].current);
    applyDesigned(index, designed, reset_stages);
}

template <typename Sample>
void ParametricEQ<Sample>::applyDesigned(std::size_t index,
                                         const filter::DesignedBand& designed,
                                         bool reset_stages) {
    for (int stage = 0; stage < designed.stage_count; ++stage) {
        const auto s = static_cast<std::size_t>(stage);
        const filter::BiquadCoefficients& coefficients = designed.stages[s];
        stages_[index][s].setCoefficients(
            {Sample(coefficients.b[0]), Sample(coefficients.b[1]), Sample(coefficients.b[2])},
            {Sample(coefficients.a[0]), Sample(coefficients.a[1]), Sample(coefficients.a[2])});
        if (reset_stages) {
            stages_[index][s].reset();
        }
    }
    stage_count_[index] = designed.stage_count;
}

template <typename Sample>
void ParametricEQ<Sample>::advanceSmoothers() {
    for (std::size_t i = 0; i < NumBands; ++i) {
        frequency_[i].next();
        q_[i].next();
        gain_[i].next();
        updateBand(i, false);
    }
}

template class ParametricEQ<float>;
template class ParametricEQ<double>;
