// Research scaffolding for the consistency-research project (Phase 5, Part D.1/H): HARD and
// SOFT degenerate-direction-aware LiDAR weighting for the main window's point-to-plane
// factors (src/core/state_manager.cpp's IncrementalOptimization, the LiDAR factor loop that
// calls Estimator::AddLiDARPointToPlaneFactor).
//
// Superseded design: an earlier version of this file (git history; see docs/DECISIONS.md's
// 2026-10-11/15 entries) implemented HARD/SOFT as modified pseudo-inverse solves plugged
// into AlignPointToPlane's GenZ-ICP loop. That loop turned out to run only ~9 times per
// sequence (a ~1s scan-to-scan bootstrap before the main window optimization takes over),
// not continuously -- so it could never implement what HARD/SOFT are supposed to do
// (continuously protect LiDAR integration against degeneracy across the whole trajectory).
// Rebuilt here at the actual continuously-running location instead.
//
// Both reuse the SAME per-window degeneracy diagnosis the project's existing radar
// reweighting (alpha, Part E.1) already computes -- the weak-subspace basis U_d (in LiDAR
// frame, rotated to world frame the same way the existing covariance-logging code already
// does: U_d^W = R_BtoW * R_LtoB * U_d) and kappa -- rather than building a second, separate
// degeneracy detector. For each LiDAR point-to-plane residual with world-frame unit normal
// n, both reduce the residual's weight in proportion to how much n aligns with the
// degenerate subspace (literally "projecting LiDAR information out of U_d", the guideline's
// own Part D.1 phrase for HARD): alignment = ||U_d^W^T n||^2 in [0,1], 0 = n orthogonal to
// every degenerate direction (fully informative, weight unchanged), 1 = n lies entirely
// within the degenerate subspace (fully untrustworthy in this window).
//
// Off by default; when the window isn't flagged degenerate (U_d empty), both return a
// multiplier of 1.0 for every residual -- upstream's plain LiDARWeight is unchanged unless
// explicitly enabled and the window is actually degenerate.
#ifndef TRAIL_RESEARCH_DEGENERACY_AWARE_LIDAR_WEIGHT_H
#define TRAIL_RESEARCH_DEGENERACY_AWARE_LIDAR_WEIGHT_H

#include <Eigen/Dense>

namespace trail::research {

    // Zhang, Kaess, Singh 2016-style hard projection, adapted to per-residual LiDAR
    // weighting (their own method operates on an aggregated ICP Hessian via a modified
    // pseudo-inverse -- see the header comment above for why that mechanism doesn't apply to
    // TRaIL's continuously-running Ceres joint optimization, and docs/DECISIONS.md for the
    // substitution this already made once, from DR-LRIO to Zhang et al., before relocating
    // here). Returns 1 - alignment: the residual's weight multiplier, exactly zeroing the
    // component of information that lies entirely within the degenerate subspace.
    // U_d_world: (d x 3) matrix of ORTHONORMAL degenerate-subspace basis row vectors in
    // world frame, d in {0, 1, 2}. Pass an empty (0 x 3) matrix when the window isn't
    // degenerate (returns 1.0 unconditionally).
    double HardProjectionWeight(const Eigen::Vector3d &n, const Eigen::MatrixXd &U_d_world);

    // Hatleskog & Alexis 2024-style smooth attenuation, adapted the same way: instead of
    // HARD's abrupt on/off cutoff, scales the alignment-based reduction by a smooth function
    // of how far kappa exceeds kappaThresh (severity = kappa / (kappa + kappaThresh), 0.5 at
    // kappa == kappaThresh, approaching 1 as kappa -> infinity, approaching 0 as kappa -> 0),
    // so the amount of information removed grows gradually with how degenerate the window
    // actually is, rather than snapping fully on the instant kappa crosses the threshold.
    // This is Hatleskog's core INSIGHT (replace a hard classification with a smooth one)
    // applied to the alignment-based mechanism above, not a transplant of their exact
    // per-eigenvalue probability formula, which assumes the same aggregated-Hessian
    // structure HardSolve above does not use here. Returns 1 - alignment*severity.
    double SoftProjectionWeight(const Eigen::Vector3d &n, const Eigen::MatrixXd &U_d_world,
                                 double kappa, double kappaThresh);

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_DEGENERACY_AWARE_LIDAR_WEIGHT_H
