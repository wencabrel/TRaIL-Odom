#include "research/scan_logger.h"
#include <iomanip>

namespace trail::research {

    ScanLogger &ScanLogger::Instance() {
        static ScanLogger instance;
        return instance;
    }

    void ScanLogger::Open(const std::string &path) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (path.empty() || file_.is_open()) { return; }
        file_.open(path, std::ios::out | std::ios::trunc);
        file_ << "window_end_time,kappa,degenerate_dim,sphericity,lambda_min,lambda_mid,"
                 "lambda_max,gamma,n_radar_inliers,n_lidar_points,reweight_ms,"
                 "radar_subspace_cond,sphericity_paper,"
                 "ba_x,ba_y,ba_z,bg_x,bg_y,bg_z,grav_x,grav_y,grav_z\n";
    }

    void ScanLogger::LogWindow(double windowEndTime, double kappa, int degenerateDim,
                                double sphericity, double lambdaMin, double lambdaMid,
                                double lambdaMax, double gamma, std::size_t nRadarInliers,
                                std::size_t nLidarPoints, double reweightMs,
                                double radarSubspaceCond, double sphericityPaper,
                                const std::array<double, 9> &baBgGravity) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!file_.is_open()) { return; }
        file_ << std::fixed << std::setprecision(9) << windowEndTime << ','
              << std::setprecision(6) << kappa << ',' << degenerateDim << ','
              << sphericity << ',' << lambdaMin << ',' << lambdaMid << ',' << lambdaMax << ','
              << gamma << ',' << nRadarInliers << ',' << nLidarPoints << ',' << reweightMs << ','
              << radarSubspaceCond << ',' << sphericityPaper;
        for (double x: baBgGravity) { file_ << ',' << x; }
        file_ << '\n';
    }

    WindowLogger &WindowLogger::Instance() {
        static WindowLogger instance;
        return instance;
    }

    void WindowLogger::Open(const std::string &path) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (path.empty() || file_.is_open()) { return; }
        file_.open(path, std::ios::out | std::ios::trunc);
        file_ << "window_start_time,window_end_time,window_s,at_cap,wall_ms\n";
    }

    void WindowLogger::LogWindow(double windowStartTime, double windowEndTime, bool atCap, double wallMs) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!file_.is_open()) { return; }
        file_ << std::fixed << std::setprecision(9) << windowStartTime << ',' << windowEndTime << ','
              << std::setprecision(6) << (windowEndTime - windowStartTime) << ',' << (atCap ? 1 : 0)
              << ',' << wallMs << '\n';
        file_.flush();
    }

}  // namespace trail::research
