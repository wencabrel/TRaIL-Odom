// Per-window diagnostic CSV log (Part H Phase 1). Off by default -- see research_config.h.
// A process-wide singleton: StateManager calls Instance().Open(...) once at startup (no-op
// if the path is empty) and Instance().LogWindow(...) once per IncrementalOptimization call.
#ifndef TRAIL_SCAN_LOGGER_H
#define TRAIL_SCAN_LOGGER_H

#include <array>
#include <fstream>
#include <mutex>
#include <string>

namespace trail::research {

    class ScanLogger {
    public:
        static ScanLogger &Instance();

        // No-op if path is empty or the logger is already open.
        void Open(const std::string &path);

        bool IsEnabled() const { return file_.is_open(); }

        void LogWindow(double windowEndTime, double kappa, int degenerateDim,
                        double sphericity, double lambdaMin, double lambdaMid,
                        double lambdaMax, double gamma, std::size_t nRadarInliers,
                        std::size_t nLidarPoints, double reweightMs,
                        double radarSubspaceCond, double sphericityPaper,
                        const std::array<double, 9> &baBgGravity);

    private:
        ScanLogger() = default;
        std::ofstream file_;
        std::mutex mutex_;
    };

    // Per-window wall-clock cost of IncrementalOptimization (the T(w) of the real-time
    // stability argument), one row per window that runs to completion. Off by default; it
    // only reads a stopwatch the function already keeps, so it cannot change the estimate.
    class WindowLogger {
    public:
        static WindowLogger &Instance();

        void Open(const std::string &path);

        bool IsEnabled() const { return file_.is_open(); }

        void LogWindow(double windowStartTime, double windowEndTime, bool atCap, double wallMs);

    private:
        WindowLogger() = default;
        std::ofstream file_;
        std::mutex mutex_;
    };

}  // namespace trail::research

#endif  // TRAIL_SCAN_LOGGER_H
