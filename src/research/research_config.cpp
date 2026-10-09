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
        return cfg;
    }

}  // namespace trail::research
