#include <array>
#include <cmath>
#include <dsp/filter/FilterChain.hpp>
#include <gtest/gtest.h>
#include <stdexcept>
#include <vector>

namespace {

std::vector<double> sine(std::size_t length) {
    std::vector<double> samples(length);
    for (std::size_t i = 0; i < length; ++i) {
        samples[i] = std::sin(0.01 * static_cast<double>(i));
    }
    return samples;
}

} // namespace

TEST(FilterChain, EmptyChainIsIdentity) {
    const std::vector<double> input = sine(64);
    std::vector<double> output(input.size(), 7.0);

    FilterChain chain;
    chain.process(input, output);

    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_NEAR(output[i], input[i], 1e-12) << "sample " << i;
    }

    std::vector<double> buffer = input;
    chain.process(buffer, buffer);
    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_NEAR(buffer[i], input[i], 1e-12) << "inplace sample " << i;
    }
}

TEST(FilterChain, SingleStageMatchesBiquad) {
    const std::array<double, 3> b {0.5, 0.3, 0.2};
    const std::array<double, 3> a {1.0, -0.2, 0.1};
    const std::vector<double> input = sine(256);

    std::vector<double> from_biquad(input.size());
    std::vector<double> from_chain(input.size());

    Biquad biquad(b, a);
    biquad.process(input, from_biquad);

    FilterChain chain;
    chain.add(Biquad(b, a));
    chain.process(input, from_chain);

    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_NEAR(from_chain[i], from_biquad[i], 1e-12) << "sample " << i;
    }
}

TEST(FilterChain, TwoStagesMatchManualCascade) {
    const std::array<double, 3> b0 {0.5, 0.3, 0.2};
    const std::array<double, 3> a0 {1.0, -0.2, 0.1};
    const std::array<double, 3> b1 {0.2, 0.5, 0.3};
    const std::array<double, 3> a1 {1.0, -0.1, 0.2};
    const std::vector<double> input = sine(256);

    std::vector<double> mid(input.size());
    std::vector<double> manual(input.size());
    std::vector<double> chained(input.size());

    Biquad first(b0, a0);
    Biquad second(b1, a1);
    first.process(input, mid);
    second.process(mid, manual);

    FilterChain chain;
    chain.add(Biquad(b0, a0));
    chain.add(Biquad(b1, a1));
    chain.process(input, chained);

    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_NEAR(chained[i], manual[i], 1e-12) << "sample " << i;
    }
}

TEST(FilterChain, ResetClearsStateButKeepsStages) {
    const std::array<double, 3> b {0.5, 0.3, 0.2};
    const std::array<double, 3> a {1.0, -0.2, 0.1};

    FilterChain chain;
    chain.add(Biquad(b, a));

    chain.processSample(1.0);
    chain.processSample(0.5);
    chain.processSample(-0.25);
    chain.reset();

    EXPECT_NEAR(chain.processSample(0.0), 0.0, 1e-12);

    Biquad fresh(b, a);
    const double samples[] = {0.8, -0.4, 0.2, 0.0, 0.0};
    for (const double sample : samples) {
        EXPECT_NEAR(chain.processSample(sample), fresh.processSample(sample), 1e-12);
    }
}

TEST(FilterChain, RejectsMismatchedBlockSizes) {
    const std::array<double, 3> b {0.5, 0.3, 0.2};
    const std::array<double, 3> a {1.0, -0.2, 0.1};

    FilterChain chain;
    chain.add(Biquad(b, a));
    Biquad reference(b, a);

    EXPECT_NEAR(chain.processSample(0.25), reference.processSample(0.25), 1e-12);

    std::vector<double> input(8, 1.0);
    std::vector<double> short_output(3, 42.0);
    std::vector<double> long_output(16, 42.0);
    std::vector<double> empty;

    EXPECT_THROW(chain.process(input, short_output), std::invalid_argument);
    EXPECT_THROW(chain.process(input, long_output), std::invalid_argument);
    EXPECT_THROW(chain.process(empty, input), std::invalid_argument);

    for (const double sample : short_output) {
        EXPECT_EQ(sample, 42.0);
    }
    for (const double sample : long_output) {
        EXPECT_EQ(sample, 42.0);
    }

    EXPECT_NEAR(chain.processSample(0.5), reference.processSample(0.5), 1e-12);
}

TEST(FilterChain, SetCoefficientsUpdatesOneStage) {
    const std::array<double, 3> b0 {0.5, 0.3, 0.2};
    const std::array<double, 3> a0 {1.0, -0.2, 0.1};
    const std::array<double, 3> b1 {0.2, 0.5, 0.3};
    const std::array<double, 3> a1 {1.0, -0.1, 0.2};
    const std::array<double, 3> identity_b {1.0, 0.0, 0.0};
    const std::array<double, 3> identity_a {1.0, 0.0, 0.0};
    const std::vector<double> input = sine(128);

    FilterChain chain;
    chain.add(Biquad(b0, a0));
    chain.add(Biquad(b1, a1));
    chain.setCoefficients(1, identity_b, identity_a);

    std::vector<double> from_chain(input.size());
    std::vector<double> from_first_only(input.size());
    chain.process(input, from_chain);

    Biquad first_only(b0, a0);
    first_only.process(input, from_first_only);

    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_NEAR(from_chain[i], from_first_only[i], 1e-12) << "sample " << i;
    }

    EXPECT_THROW(chain.setCoefficients(2, identity_b, identity_a), std::out_of_range);
}

TEST(FilterChain, AddChainAppendsStages) {
    const std::array<double, 3> b0 {0.5, 0.3, 0.2};
    const std::array<double, 3> a0 {1.0, -0.2, 0.1};
    const std::array<double, 3> b1 {0.2, 0.5, 0.3};
    const std::array<double, 3> a1 {1.0, -0.1, 0.2};
    const std::array<double, 3> b2 {0.4, 0.4, 0.2};
    const std::array<double, 3> a2 {1.0, -0.3, 0.05};
    const std::vector<double> input = sine(256);

    FilterChain head;
    head.add(Biquad(b0, a0));
    head.add(Biquad(b1, a1));

    FilterChain tail;
    tail.add(Biquad(b2, a2));

    FilterChain combined = head;
    combined.add(tail);
    combined.add(FilterChain {});

    FilterChain manual;
    manual.add(Biquad(b0, a0));
    manual.add(Biquad(b1, a1));
    manual.add(Biquad(b2, a2));

    std::vector<double> from_combined(input.size());
    std::vector<double> from_manual(input.size());
    combined.process(input, from_combined);
    manual.process(input, from_manual);

    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_NEAR(from_combined[i], from_manual[i], 1e-12) << "sample " << i;
    }
}
