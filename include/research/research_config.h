// Research scaffolding for the consistency-research project
// (TRaIL_Consistency_Research_Guideline_v2.md, Part F/H Phase 1).
//
// Not wired into Configor's YAML serialization -- every upstream config file (dataset/*)
// continues to load exactly as before, with these flags simply absent and defaulting to
// upstream behaviour. Enabled, when needed, via environment variables set by our own run
// scripts (see src/research/research_config.cpp), never by editing upstream configs.
#ifndef TRAIL_RESEARCH_CONFIG_H
#define TRAIL_RESEARCH_CONFIG_H

#include <string>

namespace trail::research {

    // Phase 2 (Part H / D.1) ablation of TRaIL's adaptive-Doppler-weighting components.
    // Every field defaults to upstream (V4) behaviour. Each variant below is this struct
    // with specific fields flipped -- see docs/DECISIONS.md for the V0-V7 -> field mapping.
    struct AblationConfig {
        bool EnableAlphaReweight = true;   // per-ray softmax reweight (reweightingRadarMeasurement)
        bool EnableGammaReweight = true;   // sphericity-based gamma scaling of radar weights
        bool EnableRadarProx = true;       // RadarFactor_prox, 2 init iterations
        bool EnableZeroVelBoost = true;    // x10 radar weight boost when |v| < 0.01
        double KappaThresh = 5.0;          // weak-axis / reweight-trigger condition number
        double Eta = 2.2;                  // softmax temperature for alpha reweight

        static AblationConfig FromEnvironment();
    };

    // Phase 4 (Part H / D.1) calibration: noise variance-component estimation (E.2,
    // "CAL") and the robust Doppler loss fix (E.4, "ROB" / fact F10). Both default to
    // upstream (V4) behaviour: no calibration, and the Cauchy loss stays unused (passed
    // as nullptr) exactly as the upstream bug does.
    //
    // CAL is BATCH, not per-window online (a deviation from the guideline's literal
    // Part E.2 steps 4-5 spec) -- see noise_calibrator.h's header comment for why: the
    // per-window online version was built, smoke-tested, and found to diverge
    // catastrophically (ATE 7-78m vs V4's ~1-2m) due to a redundancy-free MAD estimator
    // collapsing on small per-window residual counts. A first attempted fix (tighter
    // clamp) did not resolve it either, so the whole per-window approach was replaced.
    struct CalibrationConfig {
        bool EnableNoiseCalibration = false;    // CAL: E.2 variance component estimation
        bool EnableRobustDopplerLoss = false;   // ROB: E.4, the F10 fix
        double RobustLossScale = 2.0;           // Cauchy c, in whitened units (E.4)
        int WarmupWindows = 1000;               // ~20s at the default 50Hz incremental-opt rate
        int MinPooledSamples = 200;              // below this, keep the initial sigma unchanged
        double ClampMin = 0.3, ClampMax = 3.0;  // sanity bounds on the single pooled estimate, relative to initial
        // E.2 guard: exclude LiDAR residuals from windows with kappa above this. The
        // guideline's own kappa_thresh=5 (same constant as the reweight trigger, F2) is
        // NOT usable here: measured empirically on Park1, kappa is NEVER below 24 (min
        // 24.4 over 751 windows) -- with threshold=5 the guard excludes every single
        // window, so sigma_L could never calibrate at all, leaving CAL only able to
        // touch Doppler (the less-miscalibrated sensor per Part G/the toy simulation).
        // Defaulted to effectively disabled (a very large value) so sigma_L actually
        // gets a chance to calibrate, which the literal threshold never allowed.
        // CAUTION, learned the hard way: a single test with the guard disabled looked
        // great (Park1 ATE 0.608m, near V4), but did NOT replicate under a proper 3-rep
        // comparison (6.2-6.8m on Park1, 3.6-181m on BikeTunnel1 -- see
        // docs/reports/phase4.md). This dataset's own run-to-run variance (even for the
        // unmodified V0 baseline, with no calibration at all) is large enough that no
        // single-digit-rep test of this threshold choice is trustworthy either way;
        // resolving which freeze threshold is actually better requires the larger
        // many-rep comparison this value is being carried into, not another few-rep
        // test. See docs/OPEN_QUESTIONS.md.
        double FreezeKappaThresh = 1e9;
        std::string LogPath;                    // E.2 step "log every update"; empty = off

        static CalibrationConfig FromEnvironment();
    };

    struct ResearchConfig {
        // Per-window CSV diagnostic log (E.1 degeneracy detector output: kappa,
        // degenerate_dim, sphericity, eigenvalues). Off by default -- upstream behaviour.
        bool EnableScanLog = false;
        std::string ScanLogPath;

        // Per-window velocity + covariance CSV (Part E.5, Phase 3). Off by default --
        // ceres::Covariance is expensive, never run unless explicitly requested.
        bool EnableCovarianceLog = false;
        std::string CovarianceLogPath;
        bool CovarianceUseDenseSvd = false;  // Part E.5: DENSE_SVD for validation, SPARSE_QR for runs

        AblationConfig Ablation;
        CalibrationConfig Calibration;

        // Reads TRAIL_RESEARCH_SCAN_LOG_PATH, TRAIL_RESEARCH_COVARIANCE_LOG_PATH (+
        // TRAIL_RESEARCH_COVARIANCE_DENSE_SVD), the TRAIL_RESEARCH_ABLATION_*, and the
        // TRAIL_RESEARCH_CALIBRATION_* variables from the environment. Every field stays
        // at its default (upstream behaviour, zero overhead) unless set.
        static ResearchConfig FromEnvironment();
    };

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_CONFIG_H
