#include "research/degeneracy_aware_lidar_weight.h"
#include <algorithm>

namespace trail::research {

    namespace {
        double Alignment(const Eigen::Vector3d &n, const Eigen::MatrixXd &U_d_world) {
            if (U_d_world.rows() == 0) { return 0.0; }
            // ||U_d^T n||^2 = sum_i (n . u_i)^2, assuming U_d's rows are orthonormal.
            const Eigen::VectorXd proj = U_d_world * n;
            return std::min(1.0, proj.squaredNorm());
        }
    }  // namespace

    double HardProjectionWeight(const Eigen::Vector3d &n, const Eigen::MatrixXd &U_d_world) {
        return 1.0 - Alignment(n, U_d_world);
    }

    double SoftProjectionWeight(const Eigen::Vector3d &n, const Eigen::MatrixXd &U_d_world,
                                 double kappa, double kappaThresh) {
        const double alignment = Alignment(n, U_d_world);
        if (alignment <= 0.0) { return 1.0; }
        const double kappaThreshSafe = std::max(kappaThresh, 1e-9);
        const double severity = kappa / (kappa + kappaThreshSafe);
        return 1.0 - alignment * severity;
    }

}  // namespace trail::research
