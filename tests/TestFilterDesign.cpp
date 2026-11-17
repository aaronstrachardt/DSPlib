#include <cmath>
#include <dsp/filter/FilterDesign.hpp>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string_view>

namespace {

constexpr double kSampleRate = 48000.0;
constexpr double kCutoff = 1000.0;
constexpr double kQ = 1.0 / std::numbers::sqrt2;
constexpr double kDbGain = 6.0;
constexpr double kTolerance = 1e-4;

double linearGain(double db_gain) {
    return std::pow(10.0, db_gain / 20.0);
}

template <typename Filter>
double steadyDc(Filter& filter) {
    double output = 0.0;
    for (int i = 0; i < 20000; ++i) {
        output = filter.processSample(1.0);
    }
    return output;
}

template <typename Filter>
double steadyNyquist(Filter& filter) {
    double input = 0.0;
    double output = 0.0;
    for (int i = 0; i < 20000; ++i) {
        input = (i % 2 == 0) ? 1.0 : -1.0;
        output = filter.processSample(input);
    }
    return output / input;
}

template <typename Filter>
double steadySineGain(Filter& filter, double frequency) {
    const double omega = 2.0 * std::numbers::pi * frequency / kSampleRate;
    const int period = static_cast<int>(std::lround(kSampleRate / frequency));
    const int warmup = period * 400;
    const int measured = period * 40;

    for (int n = 0; n < warmup; ++n) {
        filter.processSample(std::sin(omega * n));
    }

    double sum_sin = 0.0;
    double sum_cos = 0.0;
    for (int i = 0; i < measured; ++i) {
        const int n = warmup + i;
        const double output = filter.processSample(std::sin(omega * n));
        sum_sin += output * std::sin(omega * n);
        sum_cos += output * std::cos(omega * n);
    }

    return 2.0 * std::hypot(sum_sin, sum_cos) / static_cast<double>(measured);
}

testing::AssertionResult invalidArgument(const char* expected_message, auto&& design) {
    try {
        design();
    } catch (const std::invalid_argument& error) {
        if (std::string_view(error.what()) != expected_message) {
            return testing::AssertionFailure()
                   << "message \"" << error.what() << "\", expected \"" << expected_message << "\"";
        }
        return testing::AssertionSuccess();
    } catch (const std::exception& error) {
        return testing::AssertionFailure() << "threw \"" << error.what() << "\"";
    }

    return testing::AssertionFailure() << "did not throw";
}

} // namespace

TEST(FilterDesign, Lowpass) {
    Biquad dc = filter::lowpass(kSampleRate, kCutoff, kQ);
    Biquad cutoff = filter::lowpass(kSampleRate, kCutoff, kQ);
    Biquad nyquist = filter::lowpass(kSampleRate, kCutoff, kQ);

    EXPECT_NEAR(steadyDc(dc), 1.0, kTolerance);
    EXPECT_NEAR(steadySineGain(cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_NEAR(steadyNyquist(nyquist), 0.0, kTolerance);
}

TEST(FilterDesign, Highpass) {
    Biquad dc = filter::highpass(kSampleRate, kCutoff, kQ);
    Biquad cutoff = filter::highpass(kSampleRate, kCutoff, kQ);
    Biquad nyquist = filter::highpass(kSampleRate, kCutoff, kQ);

    EXPECT_NEAR(steadyDc(dc), 0.0, kTolerance);
    EXPECT_NEAR(steadySineGain(cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_NEAR(steadyNyquist(nyquist), 1.0, kTolerance);
}

TEST(FilterDesign, Bandpass) {
    Biquad dc = filter::bandpass(kSampleRate, kCutoff, kQ);
    Biquad center = filter::bandpass(kSampleRate, kCutoff, 2.0);
    Biquad nyquist = filter::bandpass(kSampleRate, kCutoff, kQ);

    EXPECT_NEAR(steadyDc(dc), 0.0, kTolerance);
    EXPECT_NEAR(steadySineGain(center, kCutoff), 1.0, kTolerance);
    EXPECT_NEAR(steadyNyquist(nyquist), 0.0, kTolerance);
}

TEST(FilterDesign, Notch) {
    Biquad dc = filter::notch(kSampleRate, kCutoff, kQ);
    Biquad center = filter::notch(kSampleRate, kCutoff, kQ);
    Biquad nyquist = filter::notch(kSampleRate, kCutoff, kQ);

    EXPECT_NEAR(steadyDc(dc), 1.0, kTolerance);
    EXPECT_NEAR(steadySineGain(center, kCutoff), 0.0, kTolerance);
    EXPECT_NEAR(steadyNyquist(nyquist), 1.0, kTolerance);
}

TEST(FilterDesign, Allpass) {
    Biquad dc = filter::allpass(kSampleRate, kCutoff, kQ);
    Biquad center = filter::allpass(kSampleRate, kCutoff, kQ);
    Biquad nyquist = filter::allpass(kSampleRate, kCutoff, kQ);

    EXPECT_NEAR(steadyDc(dc), 1.0, kTolerance);
    EXPECT_NEAR(steadySineGain(center, kCutoff), 1.0, kTolerance);
    EXPECT_NEAR(steadyNyquist(nyquist), 1.0, kTolerance);
}

TEST(FilterDesign, Peaking) {
    const double boosted = linearGain(kDbGain);
    Biquad dc = filter::peaking(kSampleRate, kCutoff, kQ, kDbGain);
    Biquad center = filter::peaking(kSampleRate, kCutoff, kQ, kDbGain);
    Biquad nyquist = filter::peaking(kSampleRate, kCutoff, kQ, kDbGain);

    EXPECT_NEAR(steadyDc(dc), 1.0, kTolerance);
    EXPECT_NEAR(steadySineGain(center, kCutoff), boosted, kTolerance);
    EXPECT_NEAR(steadyNyquist(nyquist), 1.0, kTolerance);
}

TEST(FilterDesign, LowShelf) {
    const double boosted = linearGain(kDbGain);
    Biquad dc = filter::lowshelf(kSampleRate, kCutoff, kQ, kDbGain);
    Biquad nyquist = filter::lowshelf(kSampleRate, kCutoff, kQ, kDbGain);

    EXPECT_NEAR(steadyDc(dc), boosted, kTolerance);
    EXPECT_NEAR(steadyNyquist(nyquist), 1.0, kTolerance);
}

TEST(FilterDesign, HighShelf) {
    const double boosted = linearGain(kDbGain);
    Biquad dc = filter::highshelf(kSampleRate, kCutoff, kQ, kDbGain);
    Biquad nyquist = filter::highshelf(kSampleRate, kCutoff, kQ, kDbGain);

    EXPECT_NEAR(steadyDc(dc), 1.0, kTolerance);
    EXPECT_NEAR(steadyNyquist(nyquist), boosted, kTolerance);
}

TEST(FilterDesign, NegativeGain) {
    const double cut = linearGain(-kDbGain);
    Biquad peaking = filter::peaking(kSampleRate, kCutoff, kQ, -kDbGain);
    Biquad low_shelf = filter::lowshelf(kSampleRate, kCutoff, kQ, -kDbGain);
    Biquad high_shelf = filter::highshelf(kSampleRate, kCutoff, kQ, -kDbGain);

    EXPECT_NEAR(steadySineGain(peaking, kCutoff), cut, kTolerance);
    EXPECT_NEAR(steadyDc(low_shelf), cut, kTolerance);
    EXPECT_NEAR(steadyNyquist(high_shelf), cut, kTolerance);
}

TEST(FilterDesign, FirstOrderLowpass) {
    Biquad dc = filter::firstOrderLowpass(kSampleRate, kCutoff);
    Biquad cutoff = filter::firstOrderLowpass(kSampleRate, kCutoff);
    Biquad nyquist = filter::firstOrderLowpass(kSampleRate, kCutoff);

    EXPECT_NEAR(steadyDc(dc), 1.0, kTolerance);
    EXPECT_NEAR(steadySineGain(cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_NEAR(steadyNyquist(nyquist), 0.0, kTolerance);
}

TEST(FilterDesign, FirstOrderHighpass) {
    Biquad dc = filter::firstOrderHighpass(kSampleRate, kCutoff);
    Biquad cutoff = filter::firstOrderHighpass(kSampleRate, kCutoff);
    Biquad nyquist = filter::firstOrderHighpass(kSampleRate, kCutoff);

    EXPECT_NEAR(steadyDc(dc), 0.0, kTolerance);
    EXPECT_NEAR(steadySineGain(cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_NEAR(steadyNyquist(nyquist), 1.0, kTolerance);
}

TEST(FilterDesign, FirstOrderCoeffsMatchConvenience) {
    const auto lowpass_coeffs = filter::firstOrderLowpassCoeffs(kSampleRate, kCutoff);
    Biquad from_coeffs(lowpass_coeffs.b, lowpass_coeffs.a);
    Biquad convenience = filter::firstOrderLowpass(kSampleRate, kCutoff);

    EXPECT_NEAR(steadyDc(from_coeffs), steadyDc(convenience), kTolerance);
    EXPECT_NEAR(
        steadySineGain(from_coeffs, kCutoff), steadySineGain(convenience, kCutoff), kTolerance);

    const auto highpass_coeffs = filter::firstOrderHighpassCoeffs(kSampleRate, kCutoff);
    Biquad highpass_from_coeffs(highpass_coeffs.b, highpass_coeffs.a);
    Biquad highpass_convenience = filter::firstOrderHighpass(kSampleRate, kCutoff);

    EXPECT_NEAR(steadyDc(highpass_from_coeffs), steadyDc(highpass_convenience), kTolerance);
    EXPECT_NEAR(steadySineGain(highpass_from_coeffs, kCutoff),
                steadySineGain(highpass_convenience, kCutoff),
                kTolerance);
}

TEST(FilterDesign, FirstOrderInvalidParameters) {
    EXPECT_TRUE(
        invalidArgument("Invalid sample rate.", [] { filter::firstOrderLowpass(0.0, kCutoff); }));
    EXPECT_TRUE(invalidArgument("Invalid sample rate.",
                                [] { filter::firstOrderHighpass(-kSampleRate, kCutoff); }));
    EXPECT_TRUE(invalidArgument("Invalid cutoff frequency.",
                                [] { filter::firstOrderLowpass(kSampleRate, 0.0); }));
    EXPECT_TRUE(invalidArgument("Invalid cutoff frequency.", [] {
        filter::firstOrderHighpass(kSampleRate, kSampleRate / 2.0);
    }));
    EXPECT_TRUE(invalidArgument("Invalid cutoff frequency.", [] {
        filter::firstOrderHighpassCoeffs(kSampleRate, std::numeric_limits<double>::quiet_NaN());
    }));
}

TEST(FilterDesign, ButterworthLowpassOrder2) {
    FilterChain butter_dc = filter::butterworthLowpass(kSampleRate, kCutoff, 2);
    FilterChain butter_cutoff = filter::butterworthLowpass(kSampleRate, kCutoff, 2);
    FilterChain butter_nyquist = filter::butterworthLowpass(kSampleRate, kCutoff, 2);
    FilterChain butter_cmp = filter::butterworthLowpass(kSampleRate, kCutoff, 2);
    Biquad rbj = filter::lowpass(kSampleRate, kCutoff, kQ);

    EXPECT_NEAR(steadyDc(butter_dc), 1.0, kTolerance);
    EXPECT_NEAR(steadySineGain(butter_cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_NEAR(steadyNyquist(butter_nyquist), 0.0, kTolerance);
    EXPECT_NEAR(steadySineGain(butter_cmp, kCutoff), steadySineGain(rbj, kCutoff), kTolerance);
}

TEST(FilterDesign, ButterworthHighpassOrder2) {
    FilterChain butter = filter::butterworthHighpass(kSampleRate, kCutoff, 2);
    Biquad rbj = filter::highpass(kSampleRate, kCutoff, kQ);

    EXPECT_NEAR(steadyDc(butter), 0.0, kTolerance);

    FilterChain butter_cutoff = filter::butterworthHighpass(kSampleRate, kCutoff, 2);
    EXPECT_NEAR(steadySineGain(butter_cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);

    FilterChain butter_nyquist = filter::butterworthHighpass(kSampleRate, kCutoff, 2);
    EXPECT_NEAR(steadyNyquist(butter_nyquist), 1.0, kTolerance);

    FilterChain butter_cmp = filter::butterworthHighpass(kSampleRate, kCutoff, 2);
    EXPECT_NEAR(steadySineGain(butter_cmp, kCutoff), steadySineGain(rbj, kCutoff), kTolerance);
}

TEST(FilterDesign, ButterworthOrder4SteeperThanOrder2) {
    const double stop = 2.0 * kCutoff;

    FilterChain lp2 = filter::butterworthLowpass(kSampleRate, kCutoff, 2);
    FilterChain lp4 = filter::butterworthLowpass(kSampleRate, kCutoff, 4);
    FilterChain lp2_cutoff = filter::butterworthLowpass(kSampleRate, kCutoff, 2);
    FilterChain lp4_cutoff = filter::butterworthLowpass(kSampleRate, kCutoff, 4);

    EXPECT_NEAR(steadySineGain(lp2_cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_NEAR(steadySineGain(lp4_cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_LT(steadySineGain(lp4, stop), steadySineGain(lp2, stop));

    FilterChain hp2 = filter::butterworthHighpass(kSampleRate, kCutoff, 2);
    FilterChain hp4 = filter::butterworthHighpass(kSampleRate, kCutoff, 4);
    FilterChain hp2_cutoff = filter::butterworthHighpass(kSampleRate, kCutoff, 2);
    FilterChain hp4_cutoff = filter::butterworthHighpass(kSampleRate, kCutoff, 4);
    const double below = 0.5 * kCutoff;

    EXPECT_NEAR(steadySineGain(hp2_cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_NEAR(steadySineGain(hp4_cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_LT(steadySineGain(hp4, below), steadySineGain(hp2, below));
}

TEST(FilterDesign, ButterworthOrder3) {
    FilterChain lp = filter::butterworthLowpass(kSampleRate, kCutoff, 3);
    FilterChain lp_cutoff = filter::butterworthLowpass(kSampleRate, kCutoff, 3);
    FilterChain lp_nyquist = filter::butterworthLowpass(kSampleRate, kCutoff, 3);

    EXPECT_NEAR(steadyDc(lp), 1.0, kTolerance);
    EXPECT_NEAR(steadySineGain(lp_cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_NEAR(steadyNyquist(lp_nyquist), 0.0, kTolerance);

    FilterChain hp = filter::butterworthHighpass(kSampleRate, kCutoff, 3);
    FilterChain hp_cutoff = filter::butterworthHighpass(kSampleRate, kCutoff, 3);
    FilterChain hp_nyquist = filter::butterworthHighpass(kSampleRate, kCutoff, 3);

    EXPECT_NEAR(steadyDc(hp), 0.0, kTolerance);
    EXPECT_NEAR(steadySineGain(hp_cutoff, kCutoff), 1.0 / std::numbers::sqrt2, kTolerance);
    EXPECT_NEAR(steadyNyquist(hp_nyquist), 1.0, kTolerance);
}

TEST(FilterDesign, ButterworthInvalidOrder) {
    EXPECT_TRUE(invalidArgument("Invalid order.",
                                [] { filter::butterworthLowpass(kSampleRate, kCutoff, 0); }));
    EXPECT_TRUE(invalidArgument("Invalid order.",
                                [] { filter::butterworthHighpass(kSampleRate, kCutoff, -1); }));
    EXPECT_TRUE(invalidArgument("Invalid sample rate.",
                                [] { filter::butterworthLowpass(0.0, kCutoff, 2); }));
    EXPECT_TRUE(invalidArgument("Invalid cutoff frequency.",
                                [] { filter::butterworthHighpass(kSampleRate, 0.0, 4); }));
}

TEST(FilterDesign, InvalidSampleRate) {
    EXPECT_TRUE(invalidArgument("Invalid sample rate.", [] { filter::lowpass(0.0, kCutoff, kQ); }));
    EXPECT_TRUE(invalidArgument("Invalid sample rate.",
                                [] { filter::lowpass(-kSampleRate, kCutoff, kQ); }));
    EXPECT_TRUE(invalidArgument("Invalid sample rate.", [] {
        filter::lowpass(std::numeric_limits<double>::quiet_NaN(), kCutoff, kQ);
    }));
    EXPECT_TRUE(invalidArgument("Invalid sample rate.", [] {
        filter::lowpass(std::numeric_limits<double>::infinity(), kCutoff, kQ);
    }));
}

TEST(FilterDesign, InvalidCutoff) {
    const double nyquist = kSampleRate / 2.0;

    EXPECT_TRUE(invalidArgument("Invalid cutoff frequency.",
                                [] { filter::lowpass(kSampleRate, 0.0, kQ); }));
    EXPECT_TRUE(invalidArgument("Invalid cutoff frequency.",
                                [] { filter::lowpass(kSampleRate, -100.0, kQ); }));
    EXPECT_TRUE(invalidArgument("Invalid cutoff frequency.",
                                [&] { filter::lowpass(kSampleRate, nyquist, kQ); }));
    EXPECT_TRUE(invalidArgument("Invalid cutoff frequency.",
                                [&] { filter::lowpass(kSampleRate, nyquist + 1.0, kQ); }));
    EXPECT_TRUE(invalidArgument("Invalid cutoff frequency.", [] {
        filter::lowpass(kSampleRate, std::numeric_limits<double>::quiet_NaN(), kQ);
    }));
    EXPECT_TRUE(invalidArgument("Invalid cutoff frequency.", [] {
        filter::lowpass(kSampleRate, std::numeric_limits<double>::infinity(), kQ);
    }));
    EXPECT_NO_THROW(filter::lowpass(kSampleRate, std::nextafter(nyquist, 0.0), kQ));
}

TEST(FilterDesign, InvalidQ) {
    EXPECT_TRUE(
        invalidArgument("Invalid Q value.", [] { filter::lowpass(kSampleRate, kCutoff, 0.0); }));
    EXPECT_TRUE(
        invalidArgument("Invalid Q value.", [] { filter::lowpass(kSampleRate, kCutoff, -1.0); }));
    EXPECT_TRUE(invalidArgument("Invalid Q value.", [] {
        filter::lowpass(kSampleRate, kCutoff, std::numeric_limits<double>::quiet_NaN());
    }));
    EXPECT_TRUE(invalidArgument("Invalid Q value.", [] {
        filter::lowpass(kSampleRate, kCutoff, std::numeric_limits<double>::infinity());
    }));
    EXPECT_NO_THROW(filter::lowpass(kSampleRate, kCutoff, std::numeric_limits<double>::min()));
}

TEST(FilterDesign, InvalidGain) {
    const double gains[] = {
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity(),
    };

    for (const double gain : gains) {
        EXPECT_TRUE(invalidArgument("Invalid dB gain.",
                                    [&] { filter::peaking(kSampleRate, kCutoff, kQ, gain); }));
        EXPECT_TRUE(invalidArgument("Invalid dB gain.",
                                    [&] { filter::lowshelf(kSampleRate, kCutoff, kQ, gain); }));
        EXPECT_TRUE(invalidArgument("Invalid dB gain.",
                                    [&] { filter::highshelf(kSampleRate, kCutoff, kQ, gain); }));
    }

    EXPECT_TRUE(invalidArgument("Invalid sample rate.", [] {
        filter::peaking(0.0, kCutoff, kQ, std::numeric_limits<double>::quiet_NaN());
    }));
}

TEST(FilterDesign, CoeffsMatchConvenienceBiquad) {
    const auto lowpass_coeffs = filter::lowpassCoeffs(kSampleRate, kCutoff, kQ);
    Biquad from_coeffs(lowpass_coeffs.b, lowpass_coeffs.a);
    Biquad convenience = filter::lowpass(kSampleRate, kCutoff, kQ);

    EXPECT_NEAR(steadyDc(from_coeffs), steadyDc(convenience), kTolerance);
    EXPECT_NEAR(
        steadySineGain(from_coeffs, kCutoff), steadySineGain(convenience, kCutoff), kTolerance);

    const auto peaking_coeffs = filter::peakingCoeffs(kSampleRate, kCutoff, kQ, kDbGain);
    Biquad peaking_from_coeffs(peaking_coeffs.b, peaking_coeffs.a);
    Biquad peaking_convenience = filter::peaking(kSampleRate, kCutoff, kQ, kDbGain);

    EXPECT_NEAR(steadySineGain(peaking_from_coeffs, kCutoff),
                steadySineGain(peaking_convenience, kCutoff),
                kTolerance);
}

TEST(FilterDesign, EveryDesignRejectsZeroQ) {
    const struct {
        const char* name;
        Biquad (*design)(double, double, double);
    } designs[] = {
        {"Lowpass", filter::lowpass},
        {"Highpass", filter::highpass},
        {"Bandpass", filter::bandpass},
        {"Allpass", filter::allpass},
        {"Notch", filter::notch},
    };

    for (const auto& design : designs) {
        SCOPED_TRACE(design.name);
        EXPECT_TRUE(
            invalidArgument("Invalid Q value.", [&] { design.design(kSampleRate, kCutoff, 0.0); }));
    }

    EXPECT_TRUE(invalidArgument("Invalid Q value.",
                                [] { filter::peaking(kSampleRate, kCutoff, 0.0, kDbGain); }));
    EXPECT_TRUE(invalidArgument("Invalid Q value.",
                                [] { filter::lowshelf(kSampleRate, kCutoff, 0.0, kDbGain); }));
    EXPECT_TRUE(invalidArgument("Invalid Q value.",
                                [] { filter::highshelf(kSampleRate, kCutoff, 0.0, kDbGain); }));
}
