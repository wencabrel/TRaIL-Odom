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

    struct ResearchConfig {
        // Per-window CSV diagnostic log (E.1 degeneracy detector output: kappa,
        // degenerate_dim, sphericity, eigenvalues). Off by default -- upstream behaviour.
        bool EnableScanLog = false;
        std::string ScanLogPath;

        AblationConfig Ablation;

        // Reads TRAIL_RESEARCH_SCAN_LOG_PATH and the TRAIL_RESEARCH_ABLATION_* variables
        // from the environment. Every field stays at its default (upstream behaviour,
        // zero overhead) unless the corresponding variable is set.
        static ResearchConfig FromEnvironment();
    };

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_CONFIG_H
