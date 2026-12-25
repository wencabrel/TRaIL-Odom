#include "research/research_config.h"
#include <cstdlib>
#include <string>

namespace trail::research {

    namespace {
        bool EnvFlag(const char *name, bool defaultValue) {
            const char *v = std::getenv(name);
            if (v == nullptr || v[0] == '\0') { return defaultValue; }
            const std::string s(v);
            return !(s == "0" || s == "false" || s == "False" || s == "FALSE");
        }

        double EnvDouble(const char *name, double defaultValue) {
            const char *v = std::getenv(name);
            if (v == nullptr || v[0] == '\0') { return defaultValue; }
            return std::strtod(v, nullptr);
        }

        int EnvInt(const char *name, int defaultValue) {
            const char *v = std::getenv(name);
            if (v == nullptr || v[0] == '\0') { return defaultValue; }
            return std::atoi(v);
        }
    }  // namespace

    AblationConfig AblationConfig::FromEnvironment() {
        AblationConfig cfg;
        cfg.EnableAlphaReweight = EnvFlag("TRAIL_RESEARCH_ABLATION_ALPHA", cfg.EnableAlphaReweight);
        cfg.EnableGammaReweight = EnvFlag("TRAIL_RESEARCH_ABLATION_GAMMA", cfg.EnableGammaReweight);
        cfg.EnableRadarProx = EnvFlag("TRAIL_RESEARCH_ABLATION_PROX", cfg.EnableRadarProx);
        cfg.EnableZeroVelBoost = EnvFlag("TRAIL_RESEARCH_ABLATION_ZEROVEL", cfg.EnableZeroVelBoost);
        cfg.KappaThresh = EnvDouble("TRAIL_RESEARCH_ABLATION_KAPPA_THRESH", cfg.KappaThresh);
        cfg.Eta = EnvDouble("TRAIL_RESEARCH_ABLATION_ETA", cfg.Eta);
        cfg.RadarCondGate = EnvFlag("TRAIL_RESEARCH_ABLATION_RADAR_COND_GATE", cfg.RadarCondGate);
        cfg.RadarCondMax = EnvDouble("TRAIL_RESEARCH_ABLATION_RADAR_COND_MAX", cfg.RadarCondMax);
        cfg.PaperNormalMatrix = EnvFlag("TRAIL_RESEARCH_ABLATION_PAPER_N", cfg.PaperNormalMatrix);
        cfg.RadarElevShrink = EnvDouble("TRAIL_RESEARCH_ABLATION_RADAR_ELEV_SHRINK", cfg.RadarElevShrink);
        cfg.RadarElevDown = EnvFlag("TRAIL_RESEARCH_ABLATION_RADAR_ELEV_DOWN", cfg.RadarElevDown);
        cfg.FixedKappa = EnvDouble("TRAIL_RESEARCH_ABLATION_FIXED_KAPPA", cfg.FixedKappa);
        cfg.RadarFwdBiasEps = EnvDouble("TRAIL_RESEARCH_ABLATION_RADAR_FWD_BIAS_EPS", cfg.RadarFwdBiasEps);
        cfg.AdaptiveElevShrink = EnvFlag("TRAIL_RESEARCH_ABLATION_ADAPTIVE_ELEV", cfg.AdaptiveElevShrink);
        cfg.RadarMinBodyHeight = EnvDouble("TRAIL_RESEARCH_ABLATION_RADAR_MIN_BODY_Z", cfg.RadarMinBodyHeight);
        cfg.AdaptiveElevA = EnvDouble("TRAIL_RESEARCH_ABLATION_ADAPTIVE_ELEV_A", cfg.AdaptiveElevA);
        cfg.AdaptiveElevB = EnvDouble("TRAIL_RESEARCH_ABLATION_ADAPTIVE_ELEV_B", cfg.AdaptiveElevB);
        cfg.AdaptiveElevTauS = EnvDouble("TRAIL_RESEARCH_ABLATION_ADAPTIVE_ELEV_TAU_S", cfg.AdaptiveElevTauS);
        cfg.EstimateImuBias = EnvFlag("TRAIL_RESEARCH_ABLATION_EST_BIAS", cfg.EstimateImuBias);
        cfg.EstimateGravity = EnvFlag("TRAIL_RESEARCH_ABLATION_EST_GRAVITY", cfg.EstimateGravity);
        cfg.GammaInfoEqualize = EnvFlag("TRAIL_RESEARCH_ABLATION_GAMMA_INFO", cfg.GammaInfoEqualize);
        cfg.SolverTimeCapS = EnvDouble("TRAIL_RESEARCH_ABLATION_SOLVER_TIME_CAP_S", cfg.SolverTimeCapS);
        cfg.MaxWindowS = EnvDouble("TRAIL_RESEARCH_ABLATION_MAX_WINDOW_S", cfg.MaxWindowS);
        cfg.KnotGuardMaxStepM = EnvDouble("TRAIL_RESEARCH_ABLATION_KNOT_GUARD_M", cfg.KnotGuardMaxStepM);
        cfg.FixRadarFilterFallback = EnvFlag("TRAIL_RESEARCH_ABLATION_RADAR_FILTER_FIX", cfg.FixRadarFilterFallback);
        cfg.FixRadarProxObservabilityGate = EnvFlag("TRAIL_RESEARCH_ABLATION_PROX_OBS_GATE", cfg.FixRadarProxObservabilityGate);
        cfg.PlaneResThreshScale = EnvDouble("TRAIL_RESEARCH_ABLATION_PLANE_RES_SCALE", cfg.PlaneResThreshScale);
        return cfg;
    }

    CalibrationConfig CalibrationConfig::FromEnvironment() {
        CalibrationConfig cfg;
        cfg.EnableNoiseCalibration = EnvFlag("TRAIL_RESEARCH_CALIBRATION_CAL", cfg.EnableNoiseCalibration);
        cfg.EnableRobustDopplerLoss = EnvFlag("TRAIL_RESEARCH_CALIBRATION_ROB", cfg.EnableRobustDopplerLoss);
        cfg.RobustLossScale = EnvDouble("TRAIL_RESEARCH_CALIBRATION_ROB_SCALE", cfg.RobustLossScale);
        cfg.WarmupWindows = EnvInt("TRAIL_RESEARCH_CALIBRATION_WARMUP_WINDOWS", cfg.WarmupWindows);
        cfg.MinPooledSamples = EnvInt("TRAIL_RESEARCH_CALIBRATION_MIN_POOLED", cfg.MinPooledSamples);
        cfg.ClampMin = EnvDouble("TRAIL_RESEARCH_CALIBRATION_CLAMP_MIN", cfg.ClampMin);
        cfg.ClampMax = EnvDouble("TRAIL_RESEARCH_CALIBRATION_CLAMP_MAX", cfg.ClampMax);
        cfg.FreezeKappaThresh = EnvDouble("TRAIL_RESEARCH_CALIBRATION_FREEZE_KAPPA", cfg.FreezeKappaThresh);
        const char *logPath = std::getenv("TRAIL_RESEARCH_CALIBRATION_LOG_PATH");
        if (logPath != nullptr && logPath[0] != '\0') { cfg.LogPath = logPath; }
        return cfg;
    }

    IcpDegeneracyConfig IcpDegeneracyConfig::FromEnvironment() {
        IcpDegeneracyConfig cfg;
        cfg.EnableHard = EnvFlag("TRAIL_RESEARCH_ICP_HARD", cfg.EnableHard);
        cfg.EnableSoft = EnvFlag("TRAIL_RESEARCH_ICP_SOFT", cfg.EnableSoft);
        return cfg;
    }

    NuisanceConfig NuisanceConfig::FromEnvironment() {
        NuisanceConfig cfg;
        cfg.Enable = EnvFlag("TRAIL_RESEARCH_NUIS", cfg.Enable);
        cfg.SigmaAmb = EnvDouble("TRAIL_RESEARCH_NUIS_SIGMA_AMB", cfg.SigmaAmb);
        // TRAIL_RESEARCH_OURS enables both the nuisance-shift mechanism (same as
        // TRAIL_RESEARCH_NUIS) and the Part E.3 profile-likelihood sigma_amb estimator --
        // "OURS" is NUIS-c plus this one change (where sigma_amb comes from), not a
        // separate mechanism.
        if (EnvFlag("TRAIL_RESEARCH_OURS", false)) {
            cfg.Enable = true;
            cfg.UseProfileLikelihood = true;
        }
        cfg.UseProfileLikelihood = EnvFlag("TRAIL_RESEARCH_NUIS_PROFILE_LIKELIHOOD", cfg.UseProfileLikelihood);
        cfg.ProfileLikelihoodStep = EnvDouble("TRAIL_RESEARCH_NUIS_PL_STEP", cfg.ProfileLikelihoodStep);
        cfg.ProfileLikelihoodSigmaMin = EnvDouble("TRAIL_RESEARCH_NUIS_PL_SIGMA_MIN", cfg.ProfileLikelihoodSigmaMin);
        cfg.ProfileLikelihoodSigmaMax = EnvDouble("TRAIL_RESEARCH_NUIS_PL_SIGMA_MAX", cfg.ProfileLikelihoodSigmaMax);
        const char *plLogPath = std::getenv("TRAIL_RESEARCH_NUIS_PL_LOG_PATH");
        if (plLogPath != nullptr && plLogPath[0] != '\0') {
            cfg.ProfileLikelihoodLogPath = plLogPath;
        }
        return cfg;
    }

    ResearchConfig ResearchConfig::FromEnvironment() {
        ResearchConfig cfg;
        const char *scanLogPath = std::getenv("TRAIL_RESEARCH_SCAN_LOG_PATH");
        if (scanLogPath != nullptr && scanLogPath[0] != '\0') {
            cfg.EnableScanLog = true;
            cfg.ScanLogPath = scanLogPath;
        }
        const char *windowLogPath = std::getenv("TRAIL_RESEARCH_WINDOW_LOG_PATH");
        if (windowLogPath != nullptr && windowLogPath[0] != '\0') {
            cfg.EnableWindowLog = true;
            cfg.WindowLogPath = windowLogPath;
        }
        const char *covLogPath = std::getenv("TRAIL_RESEARCH_COVARIANCE_LOG_PATH");
        if (covLogPath != nullptr && covLogPath[0] != '\0') {
            cfg.EnableCovarianceLog = true;
            cfg.CovarianceLogPath = covLogPath;
        }
        cfg.CovarianceUseDenseSvd = EnvFlag("TRAIL_RESEARCH_COVARIANCE_DENSE_SVD", cfg.CovarianceUseDenseSvd);
        cfg.Ablation = AblationConfig::FromEnvironment();
        cfg.Calibration = CalibrationConfig::FromEnvironment();
        cfg.IcpDegeneracy = IcpDegeneracyConfig::FromEnvironment();
        cfg.Nuisance = NuisanceConfig::FromEnvironment();
        cfg.RadarMap = RadarMapConfig::FromEnvironment();
        return cfg;
    }

    RadarMapConfig RadarMapConfig::FromEnvironment() {
        RadarMapConfig cfg;
        cfg.Enable = EnvFlag("TRAIL_RESEARCH_RADAR_MAP", cfg.Enable);
        cfg.Weight = EnvDouble("TRAIL_RESEARCH_RADAR_MAP_WEIGHT", cfg.Weight);
        return cfg;
    }

}  // namespace trail::research
