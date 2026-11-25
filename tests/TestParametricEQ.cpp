#include <cmath>
#include <dsp/eq/ParametricEQ.hpp>
#include <gtest/gtest.h>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace {

constexpr double kSampleRate = 48000.0;
constexpr double kTolerance = 1e-3;

ParametricEQ<double>::Band
band(filter::FilterType type, int order, double frequency, double q = 0.707, double db_gain = 0.0) {
    ParametricEQ<double>::Band result;
    result.filter_type = type;
    result.order = order;
    result.cutoff_frequency = frequency;
    result.q = q;
    result.db_gain = db_gain;
    result.bypassed = false;
    return result;
}

double processMono(ParametricEQ<double>& eq, double sample) {
    double output = 0.0;
    eq.process(std::span<const double>(&sample, 1), std::span<double>(&output, 1));
    return output;
}

double steadyDc(ParametricEQ<double>& eq) {
    double output = 0.0;
    for (int i = 0; i < 20000; ++i) {
        output = processMono(eq, 1.0);
    }
    return output;
}

double steadySineGain(ParametricEQ<double>& eq, double frequency) {
    const double omega = 2.0 * std::numbers::pi * frequency / kSampleRate;
    const int period = static_cast<int>(std::lround(kSampleRate / frequency));
    const int warmup = period * 400;
    const int measured = period * 40;

    for (int n = 0; n < warmup; ++n) {
        processMono(eq, std::sin(omega * n));
    }

    double sum_sin = 0.0;
    double sum_cos = 0.0;
    for (int i = 0; i < measured; ++i) {
        const int n = warmup + i;
        const double output = processMono(eq, std::sin(omega * n));
        sum_sin += output * std::sin(omega * n);
        sum_cos += output * std::cos(omega * n);
    }

    return 2.0 * std::hypot(sum_sin, sum_cos) / static_cast<double>(measured);
}

std::vector<double> sine(std::size_t length) {
    std::vector<double> samples(length);
    for (std::size_t i = 0; i < length; ++i) {
        samples[i] = std::sin(0.01 * static_cast<double>(i));
    }
    return samples;
}

} // namespace

TEST(ParametricEQ, BypassedBandsPassAudio) {
    ParametricEQ<double> eq(kSampleRate);
    const std::vector<double> input = sine(256);
    std::vector<double> output(input.size(), 7.0);

    eq.process(input, output);

    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_NEAR(output[i], input[i], 1e-12) << "sample " << i;
    }
}

TEST(ParametricEQ, EmptyBlocksAreAccepted) {
    ParametricEQ<double> eq(kSampleRate);
    const std::vector<double> input;
    std::vector<double> output;

    EXPECT_NO_THROW(eq.process(input, output));
}

TEST(ParametricEQ, InPlaceMatchesSeparateBuffers) {
    const std::vector<double> input = sine(512);

    ParametricEQ<double> separate(kSampleRate);
    ParametricEQ<double> inplace(kSampleRate);
    const auto lowpass = band(filter::FilterType::Lowpass, 4, 1000.0);
    separate.setBand(0, lowpass);
    inplace.setBand(0, lowpass);

    std::vector<double> output(input.size());
    std::vector<double> buffer = input;
    separate.process(input, output);
    inplace.process(buffer, buffer);

    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_NEAR(buffer[i], output[i], 1e-12) << "sample " << i;
    }
}

TEST(ParametricEQ, BlockProcessingMatchesSampleBySample) {
    const std::vector<double> input = sine(300);
    const auto peaking = band(filter::FilterType::Peaking, 2, 1000.0, 1.0, 6.0);

    ParametricEQ<double> block_eq(kSampleRate);
    ParametricEQ<double> sample_eq(kSampleRate);
    block_eq.setBand(1, peaking);
    sample_eq.setBand(1, peaking);

    std::vector<double> block_output(input.size());
    block_eq.process(input, block_output);

    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_NEAR(processMono(sample_eq, input[i]), block_output[i], 1e-12) << "sample " << i;
    }
}

TEST(ParametricEQ, BypassSkipsAnActiveBand) {
    ParametricEQ<double> eq(kSampleRate);
    auto lowpass = band(filter::FilterType::Lowpass, 2, 1000.0);
    eq.setBand(0, lowpass);

    for (int i = 0; i < 100; ++i) {
        processMono(eq, 1.0);
    }

    lowpass.bypassed = true;
    eq.setBand(0, lowpass);

    const std::vector<double> input = sine(64);
    std::vector<double> output(input.size());
    eq.process(input, output);

    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_NEAR(output[i], input[i], 1e-12) << "sample " << i;
    }
}

TEST(ParametricEQ, PeakingReachesRequestedGainAtCutoff) {
    ParametricEQ<double> eq(kSampleRate);
    eq.setBand(0, band(filter::FilterType::Peaking, 2, 1000.0, 1.0, 6.0));

    EXPECT_NEAR(steadySineGain(eq, 1000.0), std::pow(10.0, 6.0 / 20.0), kTolerance);
}

TEST(ParametricEQ, LowShelfBoostsDcAndLeavesHighFrequencies) {
    ParametricEQ<double> eq(kSampleRate);
    eq.setBand(0, band(filter::FilterType::LowShelf, 2, 1000.0, 0.707, 6.0));

    EXPECT_NEAR(steadyDc(eq), std::pow(10.0, 6.0 / 20.0), kTolerance);
    EXPECT_NEAR(steadySineGain(eq, 8000.0), 1.0, 0.05);
}

TEST(ParametricEQ, LowpassPassesLowFrequenciesAndAttenuatesHighOnes) {
    ParametricEQ<double> eq(kSampleRate);
    eq.setBand(0, band(filter::FilterType::Lowpass, 2, 1000.0));

    EXPECT_NEAR(steadySineGain(eq, 100.0), 1.0, 0.02);
    EXPECT_LT(steadySineGain(eq, 8000.0), 0.05);
}

TEST(ParametricEQ, HigherOrderLowpassAttenuatesMore) {
    ParametricEQ<double> gentle(kSampleRate);
    ParametricEQ<double> steep(kSampleRate);
    gentle.setBand(0, band(filter::FilterType::Lowpass, 2, 1000.0));
    steep.setBand(0, band(filter::FilterType::Lowpass, 6, 1000.0));

    const double gentle_gain = steadySineGain(gentle, 4000.0);
    const double steep_gain = steadySineGain(steep, 4000.0);

    EXPECT_LT(steep_gain, gentle_gain * 0.1);
    EXPECT_GT(gentle_gain, 0.0);
}

TEST(ParametricEQ, HighpassAttenuatesLowFrequencies) {
    ParametricEQ<double> eq(kSampleRate);
    eq.setBand(0, band(filter::FilterType::Highpass, 4, 1000.0));

    EXPECT_LT(steadySineGain(eq, 100.0), 0.02);
    EXPECT_NEAR(steadySineGain(eq, 8000.0), 1.0, 0.05);
}

TEST(ParametricEQ, ChannelsKeepIndependentState) {
    ParametricEQ<double> left_eq(kSampleRate);
    ParametricEQ<double> right_eq(kSampleRate);
    const auto lowpass = band(filter::FilterType::Lowpass, 2, 1000.0);
    left_eq.setBand(0, lowpass);
    right_eq.setBand(0, lowpass);

    for (int i = 0; i < 2000; ++i) {
        processMono(left_eq, 1.0);
    }

    EXPECT_GT(std::abs(processMono(left_eq, 0.0)), 0.5);
    EXPECT_NEAR(processMono(right_eq, 0.0), 0.0, 1e-12);
}

TEST(ParametricEQ, SetSampleRateClearsFilterState) {
    ParametricEQ<double> eq(kSampleRate);
    eq.setBand(0, band(filter::FilterType::Lowpass, 2, 1000.0));
    processMono(eq, 1.0);

    eq.setSampleRate(kSampleRate);

    EXPECT_NEAR(processMono(eq, 0.0), 0.0, 1e-12);
}

TEST(ParametricEQ, SetBandRejectsAnOutOfRangeIndex) {
    ParametricEQ<double> eq(kSampleRate);
    EXPECT_THROW(
        eq.setBand(ParametricEQ<double>::NumBands, band(filter::FilterType::Peaking, 2, 1000.0)),
        std::out_of_range);
}

TEST(ParametricEQ, SetBandRejectsAnImpossibleOrder) {
    ParametricEQ<double> eq(kSampleRate);
    EXPECT_THROW(eq.setBand(0, band(filter::FilterType::Lowpass, 0, 1000.0)),
                 std::invalid_argument);
    EXPECT_THROW(eq.setBand(0, band(filter::FilterType::Lowpass, 9, 1000.0)),
                 std::invalid_argument);
}

TEST(ParametricEQ, SetBandRejectsACutoffAboveNyquist) {
    ParametricEQ<double> eq(kSampleRate);
    EXPECT_THROW(eq.setBand(0, band(filter::FilterType::Peaking, 2, kSampleRate / 2.0)),
                 std::invalid_argument);
}

TEST(ParametricEQ, TypeChangeClearsFilterState) {
    ParametricEQ<double> eq(kSampleRate);
    eq.setBand(0, band(filter::FilterType::Lowpass, 2, 1000.0));
    for (int i = 0; i < 2000; ++i) {
        processMono(eq, 1.0);
    }

    eq.setBand(0, band(filter::FilterType::Peaking, 2, 1000.0));

    EXPECT_NEAR(processMono(eq, 0.0), 0.0, 1e-12);
}

TEST(ParametricEQ, SmoothingDelaysAGainChange) {
    ParametricEQ<double> smooth(kSampleRate);
    ParametricEQ<double> instant(kSampleRate);
    const auto flat = band(filter::FilterType::Peaking, 2, 1000.0, 1.0, 0.0);
    smooth.setBand(0, flat);
    instant.setBand(0, flat);
    smooth.setSmoothingTime(0.05);

    const auto boosted = band(filter::FilterType::Peaking, 2, 1000.0, 1.0, 12.0);
    smooth.setBand(0, boosted);
    instant.setBand(0, boosted);

    const double omega = 2.0 * std::numbers::pi * 1000.0 / kSampleRate;
    double max_difference = 0.0;
    for (int n = 0; n < 64; ++n) {
        const double input = std::sin(omega * n);
        const double smooth_output = processMono(smooth, input);
        const double instant_output = processMono(instant, input);
        const double difference = std::abs(smooth_output - instant_output);
        if (difference > max_difference) {
            max_difference = difference;
        }
    }

    EXPECT_GT(max_difference, 0.05);

    for (int i = 0; i < static_cast<int>(kSampleRate); ++i) {
        processMono(smooth, 0.0);
    }
    EXPECT_NEAR(steadySineGain(smooth, 1000.0), std::pow(10.0, 12.0 / 20.0), kTolerance);
}

TEST(ParametricEQ, FloatLowpassReachesUnityAtDc) {
    ParametricEQ<float> eq(static_cast<double>(kSampleRate));
    ParametricEQ<float>::Band lowpass;
    lowpass.filter_type = filter::FilterType::Lowpass;
    lowpass.order = 2;
    lowpass.cutoff_frequency = 1000.0;
    lowpass.q = 0.707;
    lowpass.bypassed = false;
    eq.setBand(0, lowpass);

    float output = 0.0f;
    for (int i = 0; i < 20000; ++i) {
        output = eq.processSample(1.0f);
    }
    EXPECT_NEAR(output, 1.0f, 1e-3f);
}
