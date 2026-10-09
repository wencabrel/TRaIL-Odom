#include "research/noise_calibrator.h"
#include <algorithm>
#include <cmath>
#include <iomanip>

namespace trail::research {

    NoiseCalibrator::NoiseCalibrator(double sigmaLInit, double sigmaDInit, CalibrationConfig cfg)
        : sigmaL_(sigmaLInit), sigmaD_(sigmaDInit),
          sigmaLInit_(sigmaLInit), sigmaDInit_(sigmaDInit), cfg_(cfg) {}

    void NoiseCalibrator::OpenLog(const std::string &path) {
        if (path.empty() || logFile_.is_open()) { return; }
        logFile_.open(path, std::ios::out | std::ios::trunc);
        logFile_ << "t,event,sigma_L,sigma_D,n_lidar_pooled,n_doppler_pooled\n";
    }

    double NoiseCalibrator::RobustSigma(const std::vector<double> &residuals) {
        if (residuals.empty()) { return -1.0; }
        std::vector<double> sorted(residuals);
        std::sort(sorted.begin(), sorted.end());
        const double median = sorted[sorted.size() / 2];
        std::vector<double> absDev(sorted.size());
        for (std::size_t i = 0; i < sorted.size(); ++i) {
            absDev[i] = std::abs(residuals[i] - median);
        }
        std::sort(absDev.begin(), absDev.end());
        const double mad = absDev[absDev.size() / 2];
        return 1.4826 * mad;
    }

    void NoiseCalibrator::Accumulate(double windowEndTime, const std::vector<double> &lidarResiduals,
                                      const std::vector<double> &dopplerResiduals, bool lidarDegenerate) {
        if (frozen_) { return; }

        if (!lidarDegenerate) {
            lidarPool_.insert(lidarPool_.end(), lidarResiduals.begin(), lidarResiduals.end());
        }
        dopplerPool_.insert(dopplerPool_.end(), dopplerResiduals.begin(), dopplerResiduals.end());
        ++windowCount_;

        if (logFile_.is_open()) {
            logFile_ << std::fixed << std::setprecision(9) << windowEndTime
                      << ",accumulate," << sigmaL_ << ',' << sigmaD_ << ','
                      << lidarPool_.size() << ',' << dopplerPool_.size() << '\n';
        }

        if (windowCount_ >= cfg_.WarmupWindows) {
            Freeze(windowEndTime);
        }
    }

    void NoiseCalibrator::Freeze(double windowEndTime) {
        if (static_cast<int>(lidarPool_.size()) >= cfg_.MinPooledSamples) {
            const double hat = RobustSigma(lidarPool_);
            sigmaL_ = std::clamp(hat, cfg_.ClampMin * sigmaLInit_, cfg_.ClampMax * sigmaLInit_);
        }  // else: too few non-degenerate samples collected; keep sigma_L at its initial value.

        if (static_cast<int>(dopplerPool_.size()) >= cfg_.MinPooledSamples) {
            const double hat = RobustSigma(dopplerPool_);
            sigmaD_ = std::clamp(hat, cfg_.ClampMin * sigmaDInit_, cfg_.ClampMax * sigmaDInit_);
        }

        frozen_ = true;
        if (logFile_.is_open()) {
            logFile_ << std::fixed << std::setprecision(9) << windowEndTime
                      << ",freeze," << sigmaL_ << ',' << sigmaD_ << ','
                      << lidarPool_.size() << ',' << dopplerPool_.size() << '\n';
        }
    }

}  // namespace trail::research
