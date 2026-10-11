#include "research/degeneracy_aware_icp.h"
#include <algorithm>
#include <cmath>

namespace trail::research {

    namespace {
        inline Eigen::Matrix3d Skew(const Eigen::Vector3d &v) {
            Eigen::Matrix3d S;
            S << 0, -v.z(), v.y(),
                 v.z(), 0, -v.x(),
                 -v.y(), v.x(), 0;
            return S;
        }

        // Standard normal CDF via erf.
        inline double NormalCdf(double z) {
            return 0.5 * (1.0 + std::erf(z / std::sqrt(2.0)));
        }
    }  // namespace

    DegeneracySolveResult HardSolve(const Matrix6d &JTJ, const Vector6d &JTr, double kappaThresh) {
        DegeneracySolveResult result;
        Eigen::SelfAdjointEigenSolver<Matrix6d> es(JTJ);
        const Vector6d lambda = es.eigenvalues();   // ascending order (Eigen convention)
        const Matrix6d U = es.eigenvectors();
        result.eigenvalues = lambda;

        const double lambdaMax = lambda(5);
        const double epsAbs = 1e-12;
        Vector6d lambdaDagger = Vector6d::Zero();
        for (int k = 0; k < 6; ++k) {
            const bool nonDegenerate = lambda(k) > epsAbs && lambdaMax > epsAbs
                                        && (lambda(k) / lambdaMax) >= (1.0 / kappaThresh);
            lambdaDagger(k) = nonDegenerate ? (1.0 / lambda(k)) : 0.0;
        }
        result.attenuation = lambdaDagger;
        result.dx = U * lambdaDagger.asDiagonal() * U.transpose() * (-JTr);
        return result;
    }

    DegeneracySolveResult SoftSolve(const Matrix6d &JTJ, const Vector6d &JTr,
                                     const std::vector<SoftCorrespondence> &correspondences,
                                     double sigmaP, double sigmaN, double s) {
        DegeneracySolveResult result;
        Eigen::SelfAdjointEigenSolver<Matrix6d> es(JTJ);
        const Vector6d lambda = es.eigenvalues();
        const Matrix6d U = es.eigenvectors();
        result.eigenvalues = lambda;

        // Per-correspondence v_i (6x1) and Sigma_i (6x6), in TRaIL's own [translation;
        // rotation] convention (matching BuildLinearSystem's J_planar = w*[n^T, (p x n)^T],
        // so v_i := J_planar^T = w*[n; p x n]) -- derived directly from TRaIL's own Jacobian
        // convention rather than transplanting Hatleskog & Alexis's B_i verbatim (their paper
        // uses the opposite [rotation; translation] twist ordering). See degeneracy_aware_icp.h.
        //
        // Noise models (their Eq. 7-8): p_hat = p + eps, eps ~ N(0, sigmaP^2 I);
        // n_hat = n + [n]x eta, eta ~ N(0, sigmaN^2 I). To first order,
        //   delta(n)       = [n]x eta
        //   delta(p x n)   = [p]x [n]x eta - [n]x eps
        // so v_i's noise enters as w_i * B_i * [eps; eta] with
        //   B_i = [ 0,     [n]x    ]
        //         [ -[n]x, [p]x[n]x]
        const int N = static_cast<int>(correspondences.size());
        std::vector<Eigen::Vector<double, 6>> v(N);
        std::vector<Matrix6d> Sigma_i(N);
        Matrix6d Sigma = Matrix6d::Zero();

        const double sigmaP2 = sigmaP * sigmaP;
        const double sigmaN2 = sigmaN * sigmaN;
        for (int i = 0; i < N; ++i) {
            const auto &c = correspondences[i];
            const Eigen::Matrix3d Nx = Skew(c.n);
            const Eigen::Matrix3d Px = Skew(c.p);

            Eigen::Vector<double, 6> vi;
            vi.head<3>() = c.w * c.n;
            vi.tail<3>() = c.w * (c.p.cross(c.n));
            v[i] = vi;

            Eigen::Matrix<double, 6, 6> B = Eigen::Matrix<double, 6, 6>::Zero();
            B.block<3, 3>(0, 3) = Nx;                 // d(n)/d(eta)
            B.block<3, 3>(3, 0) = -Nx;                // d(p x n)/d(eps)
            B.block<3, 3>(3, 3) = Px * Nx;             // d(p x n)/d(eta)

            Eigen::Matrix<double, 6, 6> noiseCov = Eigen::Matrix<double, 6, 6>::Zero();
            noiseCov.block<3, 3>(0, 0) = sigmaP2 * Eigen::Matrix3d::Identity();  // eps
            noiseCov.block<3, 3>(3, 3) = sigmaN2 * Eigen::Matrix3d::Identity();  // eta

            Sigma_i[i] = (c.w * c.w) * B * noiseCov * B.transpose();
            Sigma += Sigma_i[i];
        }

        Vector6d pU = Vector6d::Ones();
        for (int k = 0; k < 6; ++k) {
            const Vector6d u = U.col(k);
            const double muU = u.transpose() * Sigma * u;

            double sigmaU2 = 0.0;
            for (int i = 0; i < N; ++i) {
                const double uSigmaIu = u.transpose() * Sigma_i[i] * u;
                const double uVi = u.dot(v[i]);
                sigmaU2 += 2.0 * uSigmaIu * uSigmaIu + 4.0 * uSigmaIu * uVi * uVi;
            }
            const double sigmaU = std::sqrt(std::max(sigmaU2, 0.0));

            if (sigmaU < 1e-15) {
                // No modeled noise in this direction (e.g. N==0): treat as fully informative,
                // matching the eps/lambdaMax guard in HardSolve rather than dividing by zero.
                pU(k) = 1.0;
                continue;
            }
            const double z = (lambda(k) / (s + 1.0) - muU) / sigmaU;
            pU(k) = NormalCdf(z);
        }
        result.attenuation = pU;

        Vector6d lambdaPlus = Vector6d::Zero();
        const double epsAbs = 1e-12;
        for (int k = 0; k < 6; ++k) {
            lambdaPlus(k) = (lambda(k) > epsAbs) ? (pU(k) / lambda(k)) : 0.0;
        }
        result.dx = U * lambdaPlus.asDiagonal() * U.transpose() * (-JTr);
        return result;
    }

}  // namespace trail::research
