#include "research/research_config.h"
#include <cstdlib>

namespace trail::research {

    ResearchConfig ResearchConfig::FromEnvironment() {
        ResearchConfig cfg;
        const char *scanLogPath = std::getenv("TRAIL_RESEARCH_SCAN_LOG_PATH");
        if (scanLogPath != nullptr && scanLogPath[0] != '\0') {
            cfg.EnableScanLog = true;
            cfg.ScanLogPath = scanLogPath;
        }
        return cfg;
    }

}  // namespace trail::research
