#include "research/posterior_tools.h"
#include <ceres/covariance.h>
#include <spdlog/spdlog.h>
#include <iomanip>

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

    bool ComputeVelocityCovariance(ceres::Problem &problem, RdSplineType &spline, double t,
                                    Eigen::Matrix3d &Sigma_v, bool use_dense_svd) {
        std::size_t start_idx = 0;
        const Eigen::MatrixXd Jv = VelocityJacobian(spline, t, start_idx);

        std::array<double *, 4> knot_ptrs{};
        for (int i = 0; i < 4; ++i) {
            knot_ptrs[i] = spline.GetKnot(static_cast<int>(start_idx) + i).data();
            if (!problem.HasParameterBlock(knot_ptrs[i])) {
                spdlog::warn("ComputeVelocityCovariance: knot {} at t={} is not a parameter "
                             "block in this problem (already marginalized out?)", i, t);
                return false;
            }
        }

        ceres::Covariance::Options cov_options;
        cov_options.algorithm_type = use_dense_svd ? ceres::DENSE_SVD : ceres::SPARSE_QR;
        ceres::Covariance covariance(cov_options);

        std::vector<std::pair<const double *, const double *>> blocks;
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                blocks.emplace_back(knot_ptrs[i], knot_ptrs[j]);
            }
        }
        if (!covariance.Compute(blocks, &problem)) {
            spdlog::warn("ComputeVelocityCovariance: ceres::Covariance::Compute failed at t={}", t);
            return false;
        }

        Eigen::MatrixXd Sigma_c = Eigen::MatrixXd::Zero(12, 12);
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                double block[9];
                if (!covariance.GetCovarianceBlock(knot_ptrs[i], knot_ptrs[j], block)) {
                    spdlog::warn("ComputeVelocityCovariance: GetCovarianceBlock({},{}) failed at t={}", i, j, t);
                    return false;
                }
                // ceres fills row-major.
                Sigma_c.block<3, 3>(3 * i, 3 * j) =
                    Eigen::Map<Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(block);
            }
        }

        Sigma_v = Jv * Sigma_c * Jv.transpose();

        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> es(Sigma_v, Eigen::EigenvaluesOnly);
        if (es.info() != Eigen::Success || es.eigenvalues().minCoeff() < -1e-9) {
            spdlog::warn("ComputeVelocityCovariance: Sigma_v not PSD at t={} (min eigenvalue {})",
                         t, es.eigenvalues().minCoeff());
            return false;
        }
        return true;
    }

    VelocityCovarianceLogger &VelocityCovarianceLogger::Instance() {
        static VelocityCovarianceLogger instance;
        return instance;
    }

    void VelocityCovarianceLogger::Open(const std::string &path) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (path.empty() || file_.is_open()) { return; }
        file_.open(path, std::ios::out | std::ios::trunc);
        file_ << "t,vx,vy,vz,ok,sxx,sxy,sxz,syy,syz,szz,has_weak_axis,ux,uy,uz\n";
    }

    void VelocityCovarianceLogger::LogWindow(double t, const Eigen::Vector3d &v, bool ok,
                                              const Eigen::Matrix3d &Sigma_v,
                                              bool has_weak_axis, const Eigen::Vector3d &weak_axis) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!file_.is_open()) { return; }
        file_ << std::fixed << std::setprecision(9) << t << ','
              << std::setprecision(9) << v.x() << ',' << v.y() << ',' << v.z() << ','
              << (ok ? 1 : 0) << ',';
        if (ok) {
            file_ << std::setprecision(12) << Sigma_v(0, 0) << ',' << Sigma_v(0, 1) << ','
                  << Sigma_v(0, 2) << ',' << Sigma_v(1, 1) << ',' << Sigma_v(1, 2) << ','
                  << Sigma_v(2, 2) << ',';
        } else {
            file_ << ",,,,,,";
        }
        file_ << (has_weak_axis ? 1 : 0) << ',';
        if (has_weak_axis) {
            file_ << std::setprecision(9) << weak_axis.x() << ',' << weak_axis.y() << ','
                  << weak_axis.z() << '\n';
        } else {
            file_ << ",,\n";
        }
    }

}  // namespace trail::research
