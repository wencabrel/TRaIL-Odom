// TRaIL-Odom: Tightly Coupled Continuous Time Radar-IMU-LiDAR Odometry
//             with Adaptive Doppler Weighting
// SPDX-License-Identifier: MIT
//
// Research addition (Phase 5, Part D.1/H/E.3): nuisance-shift LiDAR point-to-plane factor.
// Mirrors include/factor/lidar_point_to_plane_factor.hpp exactly, adding a per-window shared
// shift delta in R^d (d = degenerate_dim) along the world-frame degenerate subspace U_d^W:
//
//   r_L = w * ( R(t)*p + t(t) + U_d^W*delta - q ) . n
//
// delta deflates LiDAR information along U_d without discarding it (Part E.3): marginalizing
// delta is equivalent to an inflated LiDAR noise covariance sigma_L^2*I + (n U_d) diag(sigma_amb^2)
// (n U_d)^T. sigma_amb -> 0 recovers the standard (undeflected) factor; sigma_amb -> infinity
// recovers HARD's full projection. delta is a single shared parameter block per window (not
// per-residual), added once to the Ceres problem and referenced by every LiDAR residual that
// window; see docs/DECISIONS.md for the marginalization wiring that keeps it from being
// carried to the next window.
#ifndef TRAIL_LIDAR_P2P_NUISANCE_HPP
#define TRAIL_LIDAR_P2P_NUISANCE_HPP

#include <utility>
#include "ctraj/utils/eigen_utils.hpp"
#include "ctraj/utils/sophus_utils.hpp"

namespace trail {
    template<int Order>
    struct LiDARPointToPlaneNuisanceFactor {
    public:
        using SplineMetaType = ns_ctraj::SplineMeta<Configor::Prior::SplineOrder>;
    private:
        double so3DtInv, poseDtInv;

        Eigen::Vector3d p, q, n;
        std::pair<std::size_t, double> so3IU, poseIU;
        std::size_t SO3_OFFSET, POSE_OFFSET, DELTA_OFFSET;

        double weight;
        Eigen::Matrix<double, 3, Eigen::Dynamic> Ud_W;  // 3 x d, fixed per window
        int d;

    public:
        LiDARPointToPlaneNuisanceFactor(Eigen::Vector3d &p, Eigen::Vector3d &q, Eigen::Vector3d &n,
                                         double time, const SplineMetaType &so3Meta,
                                         const SplineMetaType &poseMeta, double weight,
                                         Eigen::Matrix<double, 3, Eigen::Dynamic> Ud_W)
                : so3DtInv(1.0 / so3Meta.segments.front().dt), poseDtInv(1.0 / poseMeta.segments.front().dt),
                  p(p), q(q), n(n), weight(weight), Ud_W(std::move(Ud_W)) {
            so3Meta.template ComputeSplineIndex(time, so3IU.first, so3IU.second);
            poseMeta.template ComputeSplineIndex(time, poseIU.first, poseIU.second);

            SO3_OFFSET = so3IU.first;
            POSE_OFFSET = so3Meta.NumParameters() + poseIU.first;
            DELTA_OFFSET = so3Meta.NumParameters() + poseMeta.NumParameters();
            d = static_cast<int>(this->Ud_W.cols());
        }

        static auto
        Create(Eigen::Vector3d &p, Eigen::Vector3d &q, Eigen::Vector3d &n, double time,
               const SplineMetaType &so3Meta, const SplineMetaType &poseMeta, double weight,
               const Eigen::Matrix<double, 3, Eigen::Dynamic> &Ud_W) {
            return new ceres::DynamicAutoDiffCostFunction<LiDARPointToPlaneNuisanceFactor>(
                    new LiDARPointToPlaneNuisanceFactor(p, q, n, time, so3Meta, poseMeta, weight, Ud_W)
            );
        }

        static std::size_t TypeHashCode() {
            return typeid(LiDARPointToPlaneNuisanceFactor).hash_code();
        }

    public:
        template<class T>
        bool operator()(T const *const *parBlocks, T *sResiduals) const {

            Sophus::SO3<T> SO3_CurToRef;
            ns_ctraj::CeresSplineHelper<Order>::template EvaluateLie<T, Sophus::SO3>(
                    parBlocks + SO3_OFFSET, so3IU.second, so3DtInv, &SO3_CurToRef
            );

            Eigen::Vector3<T> POSE_CurToRef;
            ns_ctraj::CeresSplineHelper<Order>::template Evaluate<T, 3, 0>(
                    parBlocks + POSE_OFFSET, poseIU.second, poseDtInv, &POSE_CurToRef
            );

            Eigen::Vector3<T> shift = Eigen::Vector3<T>::Zero();
            for (int i = 0; i < d; ++i) {
                shift += Ud_W.col(i).cast<T>() * parBlocks[DELTA_OFFSET][i];
            }

            Eigen::Map<Eigen::Vector1<T>> residuals(sResiduals);
            residuals(0, 0) = T(weight) *
                              (SO3_CurToRef * p.cast<T>() + POSE_CurToRef + shift - q.cast<T>()).dot(n.cast<T>());

            return true;
        }
    };
}
#endif
