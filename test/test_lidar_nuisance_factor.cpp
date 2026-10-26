// Part I unit test (required by the guideline for the NUIS factor): finite-difference check
// of LiDARPointToPlaneNuisanceFactor's Jacobian, focused on the delta (nuisance shift) block
// -- the part this research addition introduces on top of the existing, already-tested
// LiDARPointToPlaneFactor (the spline-evaluation machinery is shared/unchanged).
#include <gtest/gtest.h>
#include <ceres/ceres.h>
#include "config/configor.h"
#include "ctraj/core/spline_bundle.h"
#include "ctraj/spline/ceres_spline_helper.h"
#include "ctraj/spline/ceres_spline_helper_jet.h"
#include "factor/lidar_point_to_plane_factor.hpp"
#include "factor/lidar_point_to_plane_nuisance_factor.hpp"

using trail::Configor;
using SplineBundleType = ns_ctraj::SplineBundle<Configor::Prior::SplineOrder>;
using SplineMetaType = ns_ctraj::SplineMeta<Configor::Prior::SplineOrder>;

namespace {

struct Fixture {
    SplineBundleType::Ptr splines;
    std::vector<double *> so3Knots;
    std::vector<double *> poseKnots;
    SplineMetaType so3Meta, poseMeta;
    double queryTime;

    static Fixture Build() {
        Fixture f;
        auto so3Info = ns_ctraj::SplineInfo("so3", ns_ctraj::SplineType::So3Spline, 0.0, 1.0, 0.1);
        auto posInfo = ns_ctraj::SplineInfo("pos", ns_ctraj::SplineType::RdSpline, 0.0, 1.0, 0.1);
        f.splines = SplineBundleType::Create({so3Info, posInfo});

        auto &so3Spline = f.splines->GetSo3Spline("so3");
        auto &posSpline = f.splines->GetRdSpline("pos");
        so3Spline.GenRandomTrajectory(static_cast<int>(so3Spline.GetKnots().size()));
        posSpline.GenRandomTrajectory(static_cast<int>(posSpline.GetKnots().size()));

        f.queryTime = 0.42;
        f.splines->CalculateSo3SplineMeta("so3", {{f.queryTime, f.queryTime}}, f.so3Meta);
        f.splines->CalculateRdSplineMeta("pos", {{f.queryTime, f.queryTime}}, f.poseMeta);

        std::size_t so3StartIdx, poseStartIdx; double u;
        f.so3Meta.ComputeSplineIndex(f.queryTime, so3StartIdx, u);
        f.poseMeta.ComputeSplineIndex(f.queryTime, poseStartIdx, u);
        for (std::size_t i = 0; i < f.so3Meta.NumParameters(); ++i) {
            f.so3Knots.push_back(so3Spline.GetKnot(static_cast<int>(so3StartIdx + i)).data());
        }
        for (std::size_t i = 0; i < f.poseMeta.NumParameters(); ++i) {
            f.poseKnots.push_back(posSpline.GetKnot(static_cast<int>(poseStartIdx + i)).data());
        }
        return f;
    }
};

}  // namespace

TEST(LidarNuisanceFactor, DeltaGradientMatchesFiniteDifference) {
    auto fixture = Fixture::Build();

    Eigen::Vector3d p(0.3, -0.5, 1.1), q(1.0, 0.2, -0.4), n = Eigen::Vector3d(0.2, 0.9, 0.1).normalized();
    const double weight = 1.7;
    Eigen::Matrix<double, 3, Eigen::Dynamic> Ud_W(3, 2);
    Ud_W.col(0) = Eigen::Vector3d(1, 0, 0);
    Ud_W.col(1) = Eigen::Vector3d(0, 1, 0);

    trail::LiDARPointToPlaneNuisanceFactor<Configor::Prior::SplineOrder> factor(
        p, q, n, fixture.queryTime, fixture.so3Meta, fixture.poseMeta, weight, Ud_W);

    std::vector<double *> parBlocks;
    for (auto *k : fixture.so3Knots) { parBlocks.push_back(k); }
    for (auto *k : fixture.poseKnots) { parBlocks.push_back(k); }
    double delta[2] = {0.01, -0.02};
    parBlocks.push_back(delta);

    double residual0;
    ASSERT_TRUE(factor(parBlocks.data(), &residual0));

    const double eps = 1e-6;
    for (int i = 0; i < 2; ++i) {
        const double orig = delta[i];
        delta[i] = orig + eps;
        double rPlus;
        ASSERT_TRUE(factor(parBlocks.data(), &rPlus));
        delta[i] = orig - eps;
        double rMinus;
        ASSERT_TRUE(factor(parBlocks.data(), &rMinus));
        delta[i] = orig;

        const double fd = (rPlus - rMinus) / (2 * eps);
        // Closed form from the residual r = weight*(... + sum_i Ud_W.col(i)*delta_i - q).n:
        // dr/d(delta_i) = weight * Ud_W.col(i) . n.
        const double analytic = weight * Ud_W.col(i).dot(n);

        EXPECT_NEAR(fd, analytic, 1e-6) << "delta index " << i;
    }
}

TEST(LidarNuisanceFactor, ZeroDeltaRecoversStandardFactorResidual) {
    auto fixture = Fixture::Build();

    Eigen::Vector3d p(0.3, -0.5, 1.1), q(1.0, 0.2, -0.4), n = Eigen::Vector3d(0.2, 0.9, 0.1).normalized();
    const double weight = 1.7;
    Eigen::Matrix<double, 3, Eigen::Dynamic> Ud_W(3, 2);
    Ud_W.col(0) = Eigen::Vector3d(1, 0, 0);
    Ud_W.col(1) = Eigen::Vector3d(0, 1, 0);

    trail::LiDARPointToPlaneNuisanceFactor<Configor::Prior::SplineOrder> nuisFactor(
        p, q, n, fixture.queryTime, fixture.so3Meta, fixture.poseMeta, weight, Ud_W);
    trail::LiDARPointToPlaneFactor<Configor::Prior::SplineOrder> stdFactor(
        p, q, n, fixture.queryTime, fixture.so3Meta, fixture.poseMeta, weight);

    std::vector<double *> nuisParBlocks;
    std::vector<double *> stdParBlocks;
    for (auto *k : fixture.so3Knots) { nuisParBlocks.push_back(k); stdParBlocks.push_back(k); }
    for (auto *k : fixture.poseKnots) { nuisParBlocks.push_back(k); stdParBlocks.push_back(k); }
    double delta[2] = {0.0, 0.0};
    nuisParBlocks.push_back(delta);

    double nuisResidual, stdResidual;
    ASSERT_TRUE(nuisFactor(nuisParBlocks.data(), &nuisResidual));
    ASSERT_TRUE(stdFactor(stdParBlocks.data(), &stdResidual));

    EXPECT_NEAR(nuisResidual, stdResidual, 1e-12);
}
