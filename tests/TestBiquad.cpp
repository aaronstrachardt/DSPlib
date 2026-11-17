#include <array>
#include <cmath>
#include <dsp/filter/Biquad.hpp>
#include <gtest/gtest.h>
#include <span>
#include <stdexcept>
#include <vector>

TEST(Biquad, Identity) {
    const std::array<double, 3> b {1.0, 0.0, 0.0};
    const std::array<double, 3> a {1.0, 0.0, 0.0};
    Biquad filter(b, a);

    EXPECT_NEAR(filter.processSample(1.0), 1.0, 1e-9);
}

TEST(Biquad, Reset) {
    const std::array<double, 3> b {0.5, 0.3, 0.2};
    const std::array<double, 3> a {1.0, -0.2, 0.1};
    Biquad filter(b, a);

    filter.processSample(1.0);
    filter.processSample(0.5);
    filter.processSample(0.25);
    filter.reset();

    EXPECT_NEAR(filter.processSample(0.0), 0.0, 1e-9);
}

TEST(Biquad, Impulse) {
    const std::array<double, 3> b {0.5, 0.3, 0.2};
    const std::array<double, 3> a {1.0, 0.0, 0.0};
    Biquad filter(b, a);

    EXPECT_NEAR(filter.processSample(1.0), 0.5, 1e-9);
    EXPECT_NEAR(filter.processSample(0.0), 0.3, 1e-9);
    EXPECT_NEAR(filter.processSample(0.0), 0.2, 1e-9);
}

TEST(Biquad, SplitBlocksMatchWholeBuffer) {
    constexpr std::size_t kTotal = 1024;
    constexpr std::size_t kBlock = 512;
    const std::array<double, 3> b {0.5, 0.3, 0.2};
    const std::array<double, 3> a {1.0, -0.2, 0.1};

    std::vector<double> input(kTotal);
    for (std::size_t i = 0; i < kTotal; ++i) {
        input[i] = std::sin(0.01 * static_cast<double>(i));
    }

    std::vector<double> whole(kTotal);
    std::vector<double> split(kTotal);

    Biquad one_shot(b, a);
    one_shot.process(input, whole);

    Biquad chunked(b, a);
    chunked.process(std::span<const double>(input).first(kBlock),
                    std::span<double>(split).first(kBlock));
    chunked.process(std::span<const double>(input).subspan(kBlock),
                    std::span<double>(split).subspan(kBlock));

    for (std::size_t i = 0; i < kTotal; ++i) {
        EXPECT_NEAR(split[i], whole[i], 1e-12) << "sample " << i;
    }
}

TEST(Biquad, InPlaceMatchesSeparateOutput) {
    constexpr std::size_t kLength = 1024;
    const std::array<double, 3> b {0.5, 0.3, 0.2};
    const std::array<double, 3> a {1.0, -0.2, 0.1};

    std::vector<double> input(kLength);
    for (std::size_t i = 0; i < kLength; ++i) {
        input[i] = std::sin(0.01 * static_cast<double>(i));
    }

    std::vector<double> separate(kLength);
    Biquad reference(b, a);
    reference.process(input, separate);

    std::vector<double> buffer = input;
    Biquad inplace(b, a);
    inplace.process(buffer, buffer);

    for (std::size_t i = 0; i < kLength; ++i) {
        EXPECT_NEAR(buffer[i], separate[i], 1e-12) << "sample " << i;
    }
}

TEST(Biquad, RejectsMismatchedBlockSizes) {
    const std::array<double, 3> b {0.5, 0.3, 0.2};
    const std::array<double, 3> a {1.0, -0.2, 0.1};
    Biquad filter(b, a);
    Biquad reference(b, a);

    EXPECT_NEAR(filter.processSample(0.25), reference.processSample(0.25), 1e-12);

    std::vector<double> input(8, 1.0);
    std::vector<double> short_output(3, 42.0);
    std::vector<double> long_output(16, 42.0);
    std::vector<double> empty;

    EXPECT_THROW(filter.process(input, short_output), std::invalid_argument);
    EXPECT_THROW(filter.process(input, long_output), std::invalid_argument);
    EXPECT_THROW(filter.process(empty, input), std::invalid_argument);

    for (const double sample : short_output) {
        EXPECT_EQ(sample, 42.0);
    }
    for (const double sample : long_output) {
        EXPECT_EQ(sample, 42.0);
    }

    EXPECT_NEAR(filter.processSample(0.5), reference.processSample(0.5), 1e-12);
}

TEST(Biquad, SetCoefficientsKeepsState) {
    const std::array<double, 3> b {0.5, 0.3, 0.2};
    const std::array<double, 3> a {1.0, -0.2, 0.1};
    const std::array<double, 3> next_b {0.2, 0.5, 0.3};
    const std::array<double, 3> next_a {1.0, -0.1, 0.2};
    const double warmup[] = {1.0, 0.5, -0.25, 0.75};

    Biquad kept(b, a);
    Biquad wiped(b, a);
    for (const double sample : warmup) {
        kept.processSample(sample);
        wiped.processSample(sample);
    }

    kept.setCoefficients(b, a);
    wiped.reset();

    EXPECT_NEAR(wiped.processSample(0.0), 0.0, 1e-12);
    EXPECT_GT(std::abs(kept.processSample(0.0)), 1e-9);

    Biquad live(b, a);
    Biquad reference(b, a);
    for (const double sample : warmup) {
        EXPECT_NEAR(live.processSample(sample), reference.processSample(sample), 1e-12);
    }

    live.setCoefficients(next_b, next_a);
    reference.setCoefficients(next_b, next_a);

    const double after[] = {0.0, 0.3, -0.1, 0.8, 0.0, 0.0};
    for (const double sample : after) {
        EXPECT_NEAR(live.processSample(sample), reference.processSample(sample), 1e-12);
    }
}
