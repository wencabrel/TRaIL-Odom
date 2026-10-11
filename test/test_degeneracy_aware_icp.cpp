// Part I unit tests for HARD (Zhang et al. 2016) and SOFT (Hatleskog & Alexis 2024)
// degenerate-direction-aware ICP solves (research/degeneracy_aware_icp.h).
#include <gtest/gtest.h>
#include "research/degeneracy_aware_icp.h"

using trail::research::DegeneracySolveResult;
using trail::research::HardSolve;
using trail::research::SoftCorrespondence;
using trail::research::SoftSolve;
using Matrix6d = trail::research::Matrix6d;
using Vector6d = trail::research::Vector6d;

namespace {

// A well-conditioned synthetic point-to-plane system (kappa ~= 2.9, found by random search
// in Python over 20 randomly-oriented normals/points so JTJ has no small eigenvalues
// relative to its max, well under this test's kappaThresh=5).
std::vector<SoftCorrespondence> WellConditionedCorrespondences() {
    const double pts[20][3] = {
        {-1.7431, -0.0251, 0.8971}, {-0.2675, 0.2284, 0.2769}, {-0.2940, 1.5021, 0.7077},
        {0.2433, -0.4554, 0.1799}, {0.0416, -1.9414, 0.9254}, {-1.0379, -1.5704, 0.7070},
        {1.4891, 0.5155, -1.4988}, {-1.5383, 1.7337, -0.8525}, {0.4551, -0.1774, 0.4554},
        {-1.6826, -1.1569, -0.6892}, {0.2036, 0.3531, -1.4799}, {-1.0952, 1.2036, 0.2256},
        {0.5989, -0.9737, -0.6838}, {-0.7718, 0.2772, -1.1690}, {1.9990, 0.6460, 0.4424},
        {0.0427, 0.4374, 0.7843}, {-0.3621, -0.8363, -1.9424}, {-1.6372, 0.4391, 0.7382},
        {1.7678, -1.1037, -0.2351}, {-0.4483, -0.6997, -1.3634}};
    const double nrm[20][3] = {
        {0.5928, 0.0972, -0.7994}, {0.9268, 0.3029, 0.2221}, {-0.1325, 0.5715, -0.8098},
        {0.0320, -0.9334, -0.3574}, {0.7824, 0.1760, -0.5974}, {-0.3076, 0.6425, -0.7018},
        {-0.2117, 0.3670, 0.9058}, {-0.8431, 0.2205, -0.4905}, {-0.0103, 0.2620, 0.9650},
        {0.2250, 0.9510, -0.2120}, {-0.3959, 0.3635, 0.8433}, {-0.6891, 0.5849, 0.4278},
        {0.8127, -0.0534, -0.5802}, {0.9858, 0.0423, 0.1625}, {-0.3571, -0.9211, 0.1551},
        {0.7062, 0.5882, -0.3940}, {0.0724, -0.5647, -0.8221}, {-0.7695, -0.3498, -0.5344},
        {0.7834, -0.5837, -0.2133}, {0.1585, -0.2278, 0.9607}};
    std::vector<SoftCorrespondence> corr;
    for (int i = 0; i < 20; ++i) {
        SoftCorrespondence c;
        c.p = Eigen::Vector3d(pts[i][0], pts[i][1], pts[i][2]);
        c.n = Eigen::Vector3d(nrm[i][0], nrm[i][1], nrm[i][2]).normalized();
        c.w = 1.0;
        corr.push_back(c);
    }
    return corr;
}

Matrix6d HessianFrom(const std::vector<SoftCorrespondence> &corr) {
    Matrix6d H = Matrix6d::Zero();
    for (const auto &c : corr) {
        Eigen::Matrix<double, 6, 1> v;
        v.head<3>() = c.w * c.n;
        v.tail<3>() = c.w * (c.p.cross(c.n));
        H += v * v.transpose();
    }
    return H;
}

Vector6d RhsFrom(const std::vector<SoftCorrespondence> &corr, const Vector6d &trueDx) {
    // Build JTr consistent with a linearized residual r_i = v_i . dx - b_i for some true dx,
    // i.e. choose b_i so the system's unconstrained least-squares solution is trueDx.
    Vector6d JTr = Vector6d::Zero();
    for (const auto &c : corr) {
        Eigen::Matrix<double, 6, 1> v;
        v.head<3>() = c.w * c.n;
        v.tail<3>() = c.w * (c.p.cross(c.n));
        const double r = v.dot(trueDx);
        JTr += v * r;
    }
    return JTr;
}

}  // namespace

TEST(DegeneracyAwareIcp, HardSolveMatchesStandardSolveWhenWellConditioned) {
    const auto corr = WellConditionedCorrespondences();
    const Matrix6d JTJ = HessianFrom(corr);
    const Vector6d trueDx = (Vector6d() << 0.01, -0.02, 0.03, 0.001, -0.002, 0.0015).finished();
    const Vector6d JTr = -RhsFrom(corr, trueDx);  // matches BuildLinearSystem's dx = JTJ.solve(-JTr) convention

    const Vector6d standard = JTJ.ldlt().solve(-JTr);
    const auto result = HardSolve(JTJ, JTr, /*kappaThresh=*/5.0);

    EXPECT_NEAR((result.dx - standard).norm(), 0.0, 1e-8);
    for (int k = 0; k < 6; ++k) {
        EXPECT_GT(result.attenuation(k), 0.0) << "direction " << k << " should be non-degenerate";
    }
}

TEST(DegeneracyAwareIcp, HardSolveZeroesDegenerateDirection) {
    // Construct a JTJ with structurally-zero eigenvalues: every normal lies in the XY
    // plane, so z-translation and x/y-rotation receive no information at all (rank <= 3
    // out of 6). The smallest eigenvalue should be (near-)zero and fully attenuated.
    std::vector<SoftCorrespondence> corr;
    const Eigen::Vector3d normals[4] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}};
    for (int k = 0; k < 4; ++k) {
        SoftCorrespondence c;
        c.n = normals[k];
        c.p = Eigen::Vector3d(0.1, 0.2, 0.0);
        c.w = 1.0;
        corr.push_back(c);
    }
    const Matrix6d JTJ = HessianFrom(corr);
    const Vector6d JTr = (Vector6d() << 1, 1, 1, 1, 1, 1).finished();

    const auto result = HardSolve(JTJ, JTr, /*kappaThresh=*/5.0);

    // The smallest eigenvalue should be (near-)zero and its attenuation factor zero.
    EXPECT_NEAR(result.eigenvalues(0), 0.0, 1e-9);
    EXPECT_EQ(result.attenuation(0), 0.0);
}

TEST(DegeneracyAwareIcp, SoftSolveApproachesHardSolveAsNoiseVanishes) {
    // With near-zero noise, Hatleskog's soft probability p_u should saturate to 1 for every
    // non-degenerate direction and the two methods' dx should agree closely.
    const auto corr = WellConditionedCorrespondences();
    const Matrix6d JTJ = HessianFrom(corr);
    const Vector6d trueDx = (Vector6d() << 0.01, -0.02, 0.03, 0.001, -0.002, 0.0015).finished();
    const Vector6d JTr = -RhsFrom(corr, trueDx);

    const auto hard = HardSolve(JTJ, JTr, /*kappaThresh=*/5.0);
    const auto soft = SoftSolve(JTJ, JTr, corr, /*sigmaP=*/1e-6, /*sigmaN=*/1e-6, /*s=*/10.0);

    EXPECT_NEAR((soft.dx - hard.dx).norm(), 0.0, 1e-3);
    for (int k = 0; k < 6; ++k) {
        EXPECT_GT(soft.attenuation(k), 0.95);
    }
}

TEST(DegeneracyAwareIcp, SoftSolveAttenuatesDegenerateDirectionTowardZero) {
    std::vector<SoftCorrespondence> corr;
    const Eigen::Vector3d normals[4] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}};
    for (int k = 0; k < 4; ++k) {
        SoftCorrespondence c;
        c.n = normals[k];
        c.p = Eigen::Vector3d(0.1, 0.2, 0.0);
        c.w = 1.0;
        corr.push_back(c);
    }
    const Matrix6d JTJ = HessianFrom(corr);
    const Vector6d JTr = (Vector6d() << 1, 1, 1, 1, 1, 1).finished();

    const auto result = SoftSolve(JTJ, JTr, corr, /*sigmaP=*/0.02, /*sigmaN=*/0.03, /*s=*/10.0);

    // The exactly-degenerate direction (smallest eigenvalue, ~0) must get near-zero
    // probability/attenuation, same qualitative behaviour as HardSolve.
    EXPECT_LT(result.attenuation(0), 0.5);
}
