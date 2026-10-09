// Part I unit test: VelocityJacobian (research/posterior_tools.h) vs finite differences.
// Perturbs each of the 4 knots that influence Velocity(t) and checks the resulting
// central-difference velocity change against the analytic Jacobian's corresponding block.
#include <gtest/gtest.h>
#include "research/posterior_tools.h"

using trail::research::RdSplineType;
using trail::research::VelocityJacobian;

TEST(VelocityJacobian, MatchesFiniteDifferences) {
    const double dt = 0.1, start_t = 0.0;
    RdSplineType spline(dt, start_t);
    spline.GenRandomTrajectory(10);

    const double t = 0.42;  // mid-range, safely inside [start_t, (n-N)*dt)
    std::size_t start_idx = 0;
    const Eigen::MatrixXd Jv = VelocityJacobian(spline, t, start_idx);

    const double eps = 1e-6;
    for (int k = 0; k < 4; ++k) {
        for (int d = 0; d < 3; ++d) {
            auto &knot = spline.GetKnot(static_cast<int>(start_idx) + k);
            const double orig = knot(d);

            knot(d) = orig + eps;
            const Eigen::Vector3d v_plus = spline.Velocity(t);
            knot(d) = orig - eps;
            const Eigen::Vector3d v_minus = spline.Velocity(t);
            knot(d) = orig;

            const Eigen::Vector3d fd = (v_plus - v_minus) / (2 * eps);
            const Eigen::Vector3d analytic = Jv.block<3, 3>(0, 3 * k).col(d);

            EXPECT_NEAR((fd - analytic).norm(), 0.0, 1e-6)
                << "knot " << k << " dim " << d << ": fd=" << fd.transpose()
                << " analytic=" << analytic.transpose();
        }
    }
}

int main(int argc, char **argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
