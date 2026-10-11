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
        // window, so sigma_L never calibrates at all, leaving CAL only able to touch
        // Doppler (the less-miscalibrated sensor per Part G/the toy simulation). This
        // IS the intended, safe behaviour, not a bug to route around: we tried disabling
        // the guard (FreezeKappaThresh=1e9) and root-caused why that is actively harmful,
        // not just "didn't help" -- see the full writeup in docs/OPEN_QUESTIONS.md.
        // Summary: BikeTunnel1 (and, less severely, Park1) are near-degenerate LiDAR
        // geometries throughout (kappa measured up to 8512, never below ~24 anywhere on
        // Park1), which is exactly the condition the guard exists to exclude. With the
        // guard disabled, pooling residuals from these degenerate windows inflated
        // sigma_L to the clamp ceiling (3x initial, confirmed via calib.csv on a
        // diagnostic run -- both sigma_L and sigma_D froze at exactly ClampMax, meaning
        // the raw unclamped MAD estimate was even larger), globally deflating LiDAR
        // weight including in the directions that most need trust. A properly-powered
        // 10-rep comparison (results/summaries/eval_traj.csv, variant=CAL) then showed
        // catastrophic ATE with the guard disabled: ~120m mean on BikeTunnel1 (vs V0's
        // ~26m, V4's ~2m) and ~8m on Park1 (vs V0's ~4m, V4's ~0.8m). Reverted to the
        // literal guideline value; CAL therefore only ever calibrates Doppler on this
        // dataset, which is the safe, non-catastrophic, and honestly-weaker form of H1
        // that the 10-rep comparison should be re-run against.
        double FreezeKappaThresh = 5.0;
        std::string LogPath;                    // E.2 step "log every update"; empty = off

        static CalibrationConfig FromEnvironment();
    };

    // Phase 5 (Part H / D.1) HARD and SOFT degenerate-direction-aware ICP solves, applied to
    // AlignPointToPlane's GenZ-ICP loop (src/core/state_manager.cpp). See
    // include/research/degeneracy_aware_icp.h for the equations and the HARD-baseline
    // substitution (Zhang et al. 2016, not DR-LRIO -- DR-LRIO's paper contains no explicit
    // per-window degenerate-direction projection to re-implement). Both default to upstream
    // behaviour: AlignPointToPlane's plain `JTJ.ldlt().solve(-JTr)` is unchanged.
    struct IcpDegeneracyConfig {
        bool EnableHard = false;   // Zhang, Kaess, Singh 2016: hard truncated-eigenvalue pseudo-inverse
        bool EnableSoft = false;   // Hatleskog & Alexis 2024 (arXiv:2410.10784): soft probabilistic version
        // HARD reuses AblationConfig::KappaThresh (the same ratio-based condition-number
        // criterion used throughout this project, Part E.1) rather than Zhang et al.'s own
        // absolute lambda_min, which requires per-platform experimental tuning this project
        // has no principled way to reproduce.
        //
        // SOFT's noise model (sigmaP, sigmaN) per Hatleskog & Alexis Eq. 7-8:
        // sigmaP = 0.02 m: Livox Mid-360 spec sheet range precision, <=2cm @ 10m (1-sigma,
        // livoxtech.com/mid-360/specs) [FACT].
        // sigmaN = 0.03 rad (~1.7deg): NOT a direct datasheet value -- the paper derives
        // per-normal covariance from local neighbourhood point density (their Eq. 29-35,
        // Sec III-C), which this project has not implemented (would need TRaIL's own
        // plane-fitting neighbourhood exposed). This is a conservative placeholder using
        // their simpler generic model (Eq. 8) instead of the refined one. [HYP] -- needs
        // revisiting if SOFT's results end up decision-critical.
        double SigmaP = 0.02;
        double SigmaN = 0.03;
        double SoftTargetSnr = 10.0;  // s in Eq. 20; the paper's own default (10% relative error target)

        static IcpDegeneracyConfig FromEnvironment();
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
        IcpDegeneracyConfig IcpDegeneracy;

        // Reads TRAIL_RESEARCH_SCAN_LOG_PATH, TRAIL_RESEARCH_COVARIANCE_LOG_PATH (+
        // TRAIL_RESEARCH_COVARIANCE_DENSE_SVD), the TRAIL_RESEARCH_ABLATION_*, and the
        // TRAIL_RESEARCH_CALIBRATION_* variables from the environment. Every field stays
        // at its default (upstream behaviour, zero overhead) unless set.
        static ResearchConfig FromEnvironment();
    };

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_CONFIG_H
