// Part E.3 "OURS": profile-likelihood estimate of sigma_amb, one scale per weak axis.
//
// After a window's final solve, for each weak axis u_i of the degenerate subspace U_d^W:
// shift the window's LiDAR points by s*u_i for s in {-3h,-2h,-h,h,2h,3h} (h = 0.05 m by
// default), re-run data association against the (unperturbed) local map, and evaluate the
// resulting LiDAR-only chi-square cost c(s) = sum (residual/sigma_L)^2. The ambiguity
// half-width w_i is the largest |s| among the 6 shifts for which c(s)-c(0) stays below the
// chi-squared(1 dof, 95%) threshold (3.84); sigma_amb,i = max(w_i/1.96, sigma_min). If the
// cost is STILL under threshold at +-3h, the ambiguity extends past the search window --
// sigma_amb,i is set to sigma_max and the window is flagged "unbounded".
//
// This replaces NUIS-c's single hand-picked constant sigma_amb (research_config.h's
// NuisanceConfig::SigmaAmb) with a per-window, per-axis value estimated directly from the
// LiDAR cost landscape -- no tuned constant, derived from data each window. The estimate
// from window N is used as the prior scale for window N+1's nuisance-shift factor (delta
// itself is still dropped each window, never carried forward -- see state_manager.cpp's
// marginalization step; only the scalar sigma_amb is carried forward, per Part E.3's
// pseudocode "used next window").
//
// This header is the pure, unit-testable core: it takes a cost-evaluation callback rather
// than touching KNNDataAssociation/the local map/Ceres directly, so it can be tested with
// synthetic cost landscapes. See state_manager.cpp's IncrementalOptimization for the
// integration that builds the real costAt callback.
#ifndef TRAIL_RESEARCH_AMBIGUITY_PROFILER_H
#define TRAIL_RESEARCH_AMBIGUITY_PROFILER_H

#include <array>
#include <functional>

namespace trail::research {

    struct ProfileLikelihoodResult {
        double sigmaAmb = 0.0;
        bool unbounded = false;
    };

    // costAt(s) must return the LiDAR-only chi-square cost sum((residual/sigma_L)^2) for the
    // window's points shifted by s along the axis being profiled (s=0 is the actual,
    // unshifted converged state). Called exactly 7 times (s=0 once, plus the 6 offsets).
    ProfileLikelihoodResult ProfileLikelihoodSigmaAmb(
        const std::function<double(double)> &costAt,
        double h = 0.05,
        double sigmaMin = 0.005,
        double sigmaMax = 1.0,
        double chiSqThresh95_1dof = 3.84);

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_AMBIGUITY_PROFILER_H
