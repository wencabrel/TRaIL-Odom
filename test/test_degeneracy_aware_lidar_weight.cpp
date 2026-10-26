// Part I unit tests for HARD/SOFT per-residual LiDAR weighting
// (research/degeneracy_aware_lidar_weight.h).
#include <gtest/gtest.h>
#include "research/degeneracy_aware_lidar_weight.h"

using trail::research::HardProjectionWeight;
using trail::research::SoftProjectionWeight;

TEST(DegeneracyAwareLidarWeight, NoDegenerateSubspaceLeavesWeightUnchanged) {
    Eigen::MatrixXd Ud(0, 3);  // not degenerate this window
    const Eigen::Vector3d n(1, 0, 0);
    EXPECT_DOUBLE_EQ(HardProjectionWeight(n, Ud), 1.0);
    EXPECT_DOUBLE_EQ(SoftProjectionWeight(n, Ud, /*kappa=*/100.0, /*kappaThresh=*/5.0), 1.0);
}

TEST(DegeneracyAwareLidarWeight, HardZeroesFullyAlignedNormal) {
    Eigen::MatrixXd Ud(1, 3);
    Ud << 1, 0, 0;  // degenerate direction is x
    const Eigen::Vector3d n(1, 0, 0);  // normal points exactly along the degenerate direction
    EXPECT_NEAR(HardProjectionWeight(n, Ud), 0.0, 1e-12);
}

TEST(DegeneracyAwareLidarWeight, HardLeavesOrthogonalNormalUnchanged) {
    Eigen::MatrixXd Ud(1, 3);
    Ud << 1, 0, 0;
    const Eigen::Vector3d n(0, 1, 0);  // normal entirely orthogonal to the degenerate direction
    EXPECT_NEAR(HardProjectionWeight(n, Ud), 1.0, 1e-12);
}

TEST(DegeneracyAwareLidarWeight, HardPartialAlignmentGivesPartialWeight) {
    Eigen::MatrixXd Ud(1, 3);
    Ud << 1, 0, 0;
    // 45 degrees between n and the degenerate direction: alignment = cos^2(45) = 0.5.
    const Eigen::Vector3d n = Eigen::Vector3d(1, 1, 0).normalized();
    EXPECT_NEAR(HardProjectionWeight(n, Ud), 0.5, 1e-9);
}

TEST(DegeneracyAwareLidarWeight, HardTwoDimensionalSubspaceSumsAlignment) {
    Eigen::MatrixXd Ud(2, 3);
    Ud << 1, 0, 0,
          0, 1, 0;  // degenerate plane spans x and y
    const Eigen::Vector3d n(0, 0, 1);  // normal entirely out of the degenerate plane
    EXPECT_NEAR(HardProjectionWeight(n, Ud), 1.0, 1e-12);

    const Eigen::Vector3d n2 = Eigen::Vector3d(1, 0, 0);  // normal entirely in the plane
    EXPECT_NEAR(HardProjectionWeight(n2, Ud), 0.0, 1e-12);
}

TEST(DegeneracyAwareLidarWeight, SoftApproachesHardAsKappaGrows) {
    Eigen::MatrixXd Ud(1, 3);
    Ud << 1, 0, 0;
    const Eigen::Vector3d n(1, 0, 0);
    const double kappaThresh = 5.0;
    // As kappa -> infinity, severity -> 1, so SOFT should approach HARD's full zeroing.
    const double soft = SoftProjectionWeight(n, Ud, /*kappa=*/1e9, kappaThresh);
    EXPECT_NEAR(soft, 0.0, 1e-6);
}

TEST(DegeneracyAwareLidarWeight, SoftIsLessAggressiveThanHardAtModerateKappa) {
    Eigen::MatrixXd Ud(1, 3);
    Ud << 1, 0, 0;
    const Eigen::Vector3d n(1, 0, 0);
    const double kappaThresh = 5.0;
    const double hard = HardProjectionWeight(n, Ud);  // = 0.0, fully aligned
    // At kappa == kappaThresh, severity = 0.5, so SOFT should only remove half the
    // information HARD removes outright -- i.e. SOFT's weight should sit strictly between
    // HARD's 0.0 and the unweighted 1.0.
    const double soft = SoftProjectionWeight(n, Ud, kappaThresh, kappaThresh);
    EXPECT_GT(soft, hard);
    EXPECT_LT(soft, 1.0);
    EXPECT_NEAR(soft, 0.5, 1e-9);
}

TEST(DegeneracyAwareLidarWeight, SoftApproachesOneAsKappaShrinks) {
    Eigen::MatrixXd Ud(1, 3);
    Ud << 1, 0, 0;
    const Eigen::Vector3d n(1, 0, 0);
    const double soft = SoftProjectionWeight(n, Ud, /*kappa=*/1e-6, /*kappaThresh=*/5.0);
    EXPECT_NEAR(soft, 1.0, 1e-4);
}
