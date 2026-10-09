#include "research/posterior_tools.h"

namespace trail::research {

    Eigen::MatrixXd VelocityJacobian(const RdSplineType &spline, double t, std::size_t &start_idx) {
        RdSplineType::JacobianStruct J;
        spline.Velocity(t, &J);
        start_idx = J.start_idx;
        Eigen::MatrixXd Jv = Eigen::MatrixXd::Zero(3, 3 * 4);  // cubic: 4 knots
        for (int i = 0; i < 4; ++i) {
            Jv.block<3, 3>(0, 3 * i) = J.d_val_d_knot[i] * Eigen::Matrix3d::Identity();
        }
        return Jv;
    }

}  // namespace trail::research
