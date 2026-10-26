// TRaIL-Odom: Tightly Coupled Continuous Time Radar-IMU-LiDAR Odometry
//             with Adaptive Doppler Weighting
// SPDX-License-Identifier: MIT
//
// Research addition (Phase 5, Part D.1/H/E.3): prior factor on the per-window LiDAR
// nuisance-shift parameter delta (see lidar_point_to_plane_nuisance_factor.hpp), residual
// r_delta,i = delta_i / sigma_amb,i (Part E.3). Dynamically sized (d = degenerate_dim, in
// {1, 2}) since AblationConfig::KappaThresh's degeneracy detector finds a variable number of
// weak directions per window -- mirrors include/factor/bias_factor.hpp's fixed-size pattern.
#ifndef TRAIL_NUISANCE_PRIOR_FACTOR_HPP
#define TRAIL_NUISANCE_PRIOR_FACTOR_HPP

namespace trail {

    struct NuisancePriorFactor {
    private:
        Eigen::VectorXd invSigmaAmb;  // 1/sigma_amb,i per weak axis
        int d;

    public:
        explicit NuisancePriorFactor(const Eigen::VectorXd &sigmaAmb) : d(static_cast<int>(sigmaAmb.size())) {
            invSigmaAmb = sigmaAmb.cwiseInverse();
        }

        static auto Create(const Eigen::VectorXd &sigmaAmb) {
            return new ceres::DynamicAutoDiffCostFunction<NuisancePriorFactor>(new NuisancePriorFactor(sigmaAmb));
        }

        static std::size_t TypeHashCode() {
            return typeid(NuisancePriorFactor).hash_code();
        }

    public:
        /**
         * param blocks:
         * [ delta ]  (size d)
         */
        template<class T>
        bool operator()(T const *const *parBlocks, T *sResiduals) const {
            for (int i = 0; i < d; ++i) {
                sResiduals[i] = parBlocks[0][i] * T(invSigmaAmb(i));
            }
            return true;
        }
    };
}

#endif //TRAIL_NUISANCE_PRIOR_FACTOR_HPP
