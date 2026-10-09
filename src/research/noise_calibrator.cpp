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
        logFile_ << "t,sigma_L,sigma_D,sigma_L_hat,sigma_D_hat,n_lidar,n_doppler,froze_lidar\n";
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

    double NoiseCalibrator::Smooth(double sigmaPrev, double sigmaHat, double sigmaInit) const {
        if (sigmaHat <= 0.0) { return sigmaPrev; }  // no data this window -- keep previous
        double sigma = (1.0 - cfg_.SmoothingBeta) * sigmaPrev + cfg_.SmoothingBeta * sigmaHat;
        sigma = std::clamp(sigma, cfg_.ClampMin * sigmaInit, cfg_.ClampMax * sigmaInit);
        return sigma;
    }

    void NoiseCalibrator::Update(double windowEndTime, const std::vector<double> &lidarResiduals,
                                  const std::vector<double> &dopplerResiduals, bool freezeLidar) {
        double sigmaLHat = -1.0;
        if (!freezeLidar) {
            sigmaLHat = RobustSigma(lidarResiduals);
            sigmaL_ = Smooth(sigmaL_, sigmaLHat, sigmaLInit_);
        }
        const double sigmaDHat = RobustSigma(dopplerResiduals);
        sigmaD_ = Smooth(sigmaD_, sigmaDHat, sigmaDInit_);

        if (logFile_.is_open()) {
            logFile_ << std::fixed << std::setprecision(9) << windowEndTime << ','
                      << std::setprecision(9) << sigmaL_ << ',' << sigmaD_ << ','
                      << sigmaLHat << ',' << sigmaDHat << ',' << lidarResiduals.size() << ','
                      << dopplerResiduals.size() << ',' << (freezeLidar ? 1 : 0) << '\n';
        }
    }

}  // namespace trail::research
