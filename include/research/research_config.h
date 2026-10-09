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

    // Phase 4 (Part H / D.1) calibration: online noise variance-component estimation
    // (E.2, "CAL") and the robust Doppler loss fix (E.4, "ROB" / fact F10). Both default
    // to upstream (V4) behaviour: no calibration, and the Cauchy loss stays unused
    // (passed as nullptr) exactly as the upstream bug does.
    struct CalibrationConfig {
        bool EnableNoiseCalibration = false;    // CAL: E.2 variance component estimation
        bool EnableRobustDopplerLoss = false;   // ROB: E.4, the F10 fix
        double RobustLossScale = 2.0;           // Cauchy c, in whitened units (E.4)
        double SmoothingBeta = 0.05;            // E.2 step 4
        // E.2 step 4, relative to each sigma's initial value. ClampMin tightened from the
        // guideline's literal 0.2 to 0.8 after diagnosing a real collapse: with only
        // 7-44 Doppler residuals per window and a heavily-parameterized spline, the
        // redundancy-free MAD estimator (ρ_g ~ n_g, no Part E.2 Jacobian/covariance
        // correction -- out of scope here, see docs/DECISIONS.md) regularly measured
        // sigma_D_hat ~1e-5 m/s, two to three orders of magnitude below any physically
        // plausible Doppler noise -- a measurement artifact of near-perfect per-window
        // fits, not genuine noise. Left uncorrected, this drove sigma_D to its clamp
        // floor and caused catastrophic divergence (ATE 7-78m vs V4's ~1-2m). 0.8 caps
        // how far the uncorrected estimator is trusted to move sigma downward from the
        // upstream-assumed value while still allowing upward correction (ClampMax=5.0
        // unchanged) and smoothing (SmoothingBeta) toward it over time.
        double ClampMin = 0.8, ClampMax = 5.0;
        double FreezeKappaThresh = 5.0;         // E.2 guard: freeze sigma_L when the LiDAR scan is degenerate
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
