// Research scaffolding for the consistency-research project (Phase 5, Part D.1/H): HARD and
// SOFT degenerate-direction-aware linear solves for AlignPointToPlane's GenZ-ICP loop
// (src/core/state_manager.cpp's BuildLinearSystem/AlignPointToPlane).
//
// Both replace the single line `JTJ.ldlt().solve(-JTr)` with a modified pseudo-inverse that
// attenuates the solution along degenerate directions of the 6x6 point-to-plane Hessian JTJ,
// rather than solving for them outright. Off by default; upstream's plain `.ldlt().solve()`
// is unchanged unless explicitly enabled.
//
// HARD: Zhang, Kaess, Singh, "On degeneracy of optimization-based state estimation problems,"
// ICRA 2016 -- a hard 0/1 truncated-eigenvalue pseudo-inverse (their Eq. 21), the established
// baseline that Hatleskog & Alexis (below) generalize. The guideline's own Part D.1 table
// describes HARD as "a re-implementation of DR-LRIO's idea" of projecting LiDAR information
// out of degenerate directions -- but DR-LRIO (Nissov et al., ICRA 2024, arXiv:2403.05332)
// does not contain any such explicit per-window projection step: its degeneracy robustness
// is emergent from using many individual per-feature point-to-plane/point-to-line factors in
// a factor graph (structurally the same kind of per-point rank-1 factor TRaIL's own LiDAR
// factor already uses), not a distinct technique to port over. Substituted Zhang et al.'s
// method instead, since it is the actual explicit "discard information along degenerate
// directions" baseline this project's H4 ("NUIS retains information HARD discards") needs to
// be testable against, and it shares the exact same mechanism as SOFT below (same modified
// pseudo-inverse, hard threshold vs smooth probability) -- see docs/DECISIONS.md.
//
// SOFT: Hatleskog & Alexis, "Probabilistic Degeneracy Detection for Point-to-Plane Error
// Minimization," RA-L 2024, arXiv:2410.10784 -- a smooth, noise-propagated probability
// p_u in [0,1] that each eigendirection u of JTJ is non-degenerate (their Eq. 12-24),
// replacing HARD's binary indicator with E[indicator] under a Gaussian noise model on the
// points and normals feeding the Hessian.
#ifndef TRAIL_RESEARCH_DEGENERACY_AWARE_ICP_H
#define TRAIL_RESEARCH_DEGENERACY_AWARE_ICP_H

#include <vector>
#include <Eigen/Dense>

namespace trail::research {

    using Matrix6d = Eigen::Matrix<double, 6, 6>;
    using Vector6d = Eigen::Matrix<double, 6, 1>;

    struct DegeneracySolveResult {
        Vector6d dx = Vector6d::Zero();
        Vector6d eigenvalues = Vector6d::Zero();   // lambda_k, descending as returned by Eigen
        Vector6d attenuation = Vector6d::Zero();   // lambda_dagger_k (HARD, in {0,1}) or p_u_k (SOFT, in [0,1])
    };

    // Zhang et al. 2016, Eq. 21: lambda_dagger_k = 1/lambda_k if lambda_k/lambda_max >= 1/kappaThresh,
    // else 0. Reuses the same ratio-based condition-number criterion as Part E.1's kappa_thresh
    // (AblationConfig::KappaThresh), rather than Zhang et al.'s own absolute lambda_min, which
    // requires per-platform experimental tuning this project has no principled way to reproduce.
    DegeneracySolveResult HardSolve(const Matrix6d &JTJ, const Vector6d &JTr, double kappaThresh);

    // One LiDAR point-to-plane correspondence's inputs to Hatleskog & Alexis's noise model
    // (their Eq. 7-8, 12-13): the correspondence point p (frame consistent with JTJ/JTr's
    // construction, i.e. the local ICP-perturbation frame used in BuildLinearSystem), unit
    // normal n, and residual weight w (matching J_planar = w*[n^T, (p x n)^T] in
    // BuildLinearSystem's compute_jacobian_and_residual_planar).
    struct SoftCorrespondence {
        Eigen::Vector3d p;
        Eigen::Vector3d n;
        double w;
    };

    // Hatleskog & Alexis 2024, Eq. 12-24. sigmaP, sigmaN: isotropic std devs of the point
    // position noise (Eq. 7) and normal rotational-perturbation noise (Eq. 8), in metres and
    // radians respectively. s: target signal-to-noise ratio (Eq. 20); the paper uses s=10 for
    // a 10% relative-error target and we keep that default.
    DegeneracySolveResult SoftSolve(const Matrix6d &JTJ, const Vector6d &JTr,
                                     const std::vector<SoftCorrespondence> &correspondences,
                                     double sigmaP, double sigmaN, double s = 10.0);

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_DEGENERACY_AWARE_ICP_H
