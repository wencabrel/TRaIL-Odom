// Part I unit tests for the Part E.3 "OURS" profile-likelihood sigma_amb estimator
// (research/ambiguity_profiler.h). Uses synthetic cost landscapes (no KNNDataAssociation/
// Ceres dependency) to test the pure search logic in isolation.
#include <cmath>
#include <gtest/gtest.h>
#include "research/ambiguity_profiler.h"

using trail::research::ProfileLikelihoodSigmaAmb;

namespace {
// A quadratic cost c(s) = c0 + k*s^2 is the simplest well-behaved ambiguity profile: cost
// increases away from the true optimum, curvature k controls how quickly.
auto QuadraticCost(double c0, double k) {
    return [c0, k](double s) { return c0 + k * s * s; };
}
}  // namespace

TEST(AmbiguityProfiler, SharpCostGivesSmallSigmaAmbClampedToMin) {
    // k large enough that even the smallest offset (h) already exceeds the chi-sq threshold
    // -- the true ambiguity is narrower than the search resolution, so sigma_amb should
    // clamp to sigma_min rather than report zero.
    auto costAt = QuadraticCost(10.0, /*k=*/1e6);
    auto result = ProfileLikelihoodSigmaAmb(costAt, /*h=*/0.05, /*sigmaMin=*/0.005,
                                             /*sigmaMax=*/1.0, /*chiSqThresh95_1dof=*/3.84);
    EXPECT_FALSE(result.unbounded);
    EXPECT_DOUBLE_EQ(result.sigmaAmb, 0.005);
}

TEST(AmbiguityProfiler, FlatCostWithinSearchWindowIsFlaggedUnbounded) {
    // Perfectly flat cost: every shift stays under threshold, including +-3h -- the
    // ambiguity extends past what was searched.
    auto costAt = [](double /*s*/) { return 5.0; };
    auto result = ProfileLikelihoodSigmaAmb(costAt);
    EXPECT_TRUE(result.unbounded);
    EXPECT_DOUBLE_EQ(result.sigmaAmb, 1.0);  // default sigmaMax
}

TEST(AmbiguityProfiler, ModerateCurvatureGivesIntermediateSigmaAmb) {
    // Choose k so that the cost crosses the threshold between 2h and 3h: delta(2h) < 3.84
    // <= delta(3h). With h=0.05, 2h=0.1, 3h=0.15.
    const double h = 0.05;
    const double k = 3.84 / ((2.5 * h) * (2.5 * h));  // crosses midway between 2h and 3h
    auto costAt = QuadraticCost(0.0, k);
    auto result = ProfileLikelihoodSigmaAmb(costAt, h);
    EXPECT_FALSE(result.unbounded);
    // max |s| still under threshold should be 2h = 0.1
    EXPECT_NEAR(result.sigmaAmb, (2.0 * h) / 1.96, 1e-9);
}

TEST(AmbiguityProfiler, AsymmetricCostUsesTheWiderSide) {
    // Cost that only grows on the positive side (e.g. a one-sided obstruction); negative
    // side stays flat under threshold out to -3h -- this alone triggers "unbounded" per the
    // spec (c(s) still under threshold at either +-3h), even though the positive side is
    // sharply bounded.
    auto costAt = [](double s) { return s < 0.0 ? 0.0 : 1e6 * s * s; };
    auto result = ProfileLikelihoodSigmaAmb(costAt);
    EXPECT_TRUE(result.unbounded);
}
