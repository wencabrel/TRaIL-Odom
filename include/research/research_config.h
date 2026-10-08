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

    struct ResearchConfig {
        // Per-window CSV diagnostic log (E.1 degeneracy detector output: kappa,
        // degenerate_dim, sphericity, eigenvalues). Off by default -- upstream behaviour.
        bool EnableScanLog = false;
        std::string ScanLogPath;

        // Reads TRAIL_RESEARCH_SCAN_LOG_PATH from the environment; if set and non-empty,
        // enables the scan log at that path. Otherwise every field stays at its default
        // (upstream behaviour, zero overhead).
        static ResearchConfig FromEnvironment();
    };

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_CONFIG_H
