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
        cfg.SigmaP = EnvDouble("TRAIL_RESEARCH_ICP_SIGMA_P", cfg.SigmaP);
        cfg.SigmaN = EnvDouble("TRAIL_RESEARCH_ICP_SIGMA_N", cfg.SigmaN);
        cfg.SoftTargetSnr = EnvDouble("TRAIL_RESEARCH_ICP_SOFT_SNR", cfg.SoftTargetSnr);
        return cfg;
    }

    ResearchConfig ResearchConfig::FromEnvironment() {
        ResearchConfig cfg;
        const char *scanLogPath = std::getenv("TRAIL_RESEARCH_SCAN_LOG_PATH");
        if (scanLogPath != nullptr && scanLogPath[0] != '\0') {
            cfg.EnableScanLog = true;
            cfg.ScanLogPath = scanLogPath;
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
        return cfg;
    }

}  // namespace trail::research
