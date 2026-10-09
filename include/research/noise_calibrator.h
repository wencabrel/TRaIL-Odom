// Noise calibration (Part E.2, Phase 4, H1) -- BATCH, not per-window online.
//
// Deviation from the guideline's literal spec (Part E.2 steps 4-5: exponentially-smoothed,
// every-window updates), made after diagnosing a real divergence: with only 7-44 Doppler
// residuals and ~600 LiDAR residuals per window against a heavily-parameterized spline, the
// redundancy-free per-window MAD estimator (no Part E.2 Jacobian/covariance correction,
// out of scope here) regularly collapsed sigma_D by 1000x due to near-perfect per-window
// fits that are a measurement artifact, not genuine noise -- causing catastrophic
// divergence (ATE 7-78m vs V4's ~1-2m) even after a first attempted fix (tighter clamp)
// failed to resolve it.
//
// Simplified design: pool residuals across many windows (WarmupWindows) before estimating
// anything, then freeze sigma_L/sigma_D as a single one-time estimate for the rest of the
// run. Pooling thousands of residuals instead of dozens is far more statistically stable,
// and freezing after one estimate removes the per-window feedback loop entirely -- at the
// cost of no longer adapting to noise that changes over the course of a run. This still
// tests H1's actual question ("is the upstream fixed weight just miscalibrated"), just as
// a single better-calibrated fixed weight rather than a continuously-adaptive one.
#ifndef TRAIL_RESEARCH_NOISE_CALIBRATOR_H
#define TRAIL_RESEARCH_NOISE_CALIBRATOR_H

#include <vector>
#include <fstream>
#include "research/research_config.h"

namespace trail::research {

    class NoiseCalibrator {
    public:
        NoiseCalibrator(double sigmaLInit, double sigmaDInit, CalibrationConfig cfg);

        // Part E.2 step "log every update" -- here, logs the warmup accumulation and the
        // single freeze event. No-op if path is empty.
        void OpenLog(const std::string &path);

        // Call once per window. During warmup, pools residuals (lidarResiduals only if
        // !lidarDegenerate, matching the guideline's E.2 guard: a correlated association
        // error in degenerate scans would otherwise bias the LiDAR estimate). Once the
        // warmup window count is reached, computes sigma_L/sigma_D once from the pooled
        // residuals (or leaves them at their initial value if too few samples were
        // collected) and freezes; subsequent calls are then no-ops.
        void Accumulate(double windowEndTime, const std::vector<double> &lidarResiduals,
                         const std::vector<double> &dopplerResiduals, bool lidarDegenerate);

        double SigmaL() const { return sigmaL_; }
        double SigmaD() const { return sigmaD_; }
        bool IsFrozen() const { return frozen_; }

    private:
        static double RobustSigma(const std::vector<double> &residuals);
        void Freeze(double windowEndTime);

        double sigmaL_, sigmaD_;
        const double sigmaLInit_, sigmaDInit_;
        const CalibrationConfig cfg_;
        std::vector<double> lidarPool_, dopplerPool_;
        int windowCount_ = 0;
        bool frozen_ = false;
        std::ofstream logFile_;
    };

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_NOISE_CALIBRATOR_H
