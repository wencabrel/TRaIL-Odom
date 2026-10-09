// Posterior covariance / velocity Jacobian helpers (Part E.5, Phase 3, H2).
#ifndef TRAIL_RESEARCH_POSTERIOR_TOOLS_H
#define TRAIL_RESEARCH_POSTERIOR_TOOLS_H

#include <Eigen/Dense>
#include <ceres/problem.h>
#include <fstream>
#include <mutex>
#include "ctraj/core/spline_bundle.h"
#include "config/configor.h"

namespace trail::research {

    using RdSplineType = ns_ctraj::SplineBundle<Configor::Prior::SplineOrder>::RdSplineType;

    // World-frame velocity Jacobian d(v)/d(knot) at time t, for the 4 (cubic) knots that
    // influence the spline's value there. Returns a 3x12 matrix (3 x (3*4), one 3x3
    // identity block per knot scaled by that knot's scalar Jacobian weight) and the index
    // of the first affected knot via start_idx, matching the layout
    // AddRdKnotsData/paramBlockVec use elsewhere in this codebase.
    Eigen::MatrixXd VelocityJacobian(const RdSplineType &spline, double t, std::size_t &start_idx);

    // Posterior world-frame velocity covariance at time t (Part E.5): Sigma_v = Jv *
    // Sigma_c * Jv^T, where Sigma_c is the 12x12 covariance of the 4 knots influencing
    // Velocity(t), extracted from `problem` via ceres::Covariance. `problem` must be the
    // already-solved problem whose parameter blocks include those knots as plain
    // Euclidean (non-manifold) double[3] blocks -- true for every pose-spline knot in
    // this codebase (AddRdKnotsData adds them as such). Returns false (and leaves Sigma_v
    // unchanged) if ceres::Covariance::Compute fails -- callers must log this per Part I
    // ("record ... ceres::Covariance failure rate"), never treat a failure as zero
    // covariance.
    bool ComputeVelocityCovariance(ceres::Problem &problem, RdSplineType &spline,
                                    double t, Eigen::Matrix3d &Sigma_v, bool use_dense_svd = false);

    // Per-window velocity + covariance CSV log. Also records ok=0 rows on
    // ComputeVelocityCovariance failure (Part I: "record ... ceres::Covariance failure
    // rate") -- never silently skips a failed window.
    class VelocityCovarianceLogger {
    public:
        static VelocityCovarianceLogger &Instance();
        void Open(const std::string &path);
        bool IsEnabled() const { return file_.is_open(); }
        // weak_axis: world-frame primary weak-direction unit vector (Part E.1), if any
        // existed this window (has_weak_axis=false -> window was well-conditioned; the
        // row logs NaN for ux,uy,uz and is excluded from directional NEES).
        void LogWindow(double t, const Eigen::Vector3d &v, bool ok, const Eigen::Matrix3d &Sigma_v,
                       bool has_weak_axis, const Eigen::Vector3d &weak_axis);

    private:
        VelocityCovarianceLogger() = default;
        std::ofstream file_;
        std::mutex mutex_;
    };

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_POSTERIOR_TOOLS_H
