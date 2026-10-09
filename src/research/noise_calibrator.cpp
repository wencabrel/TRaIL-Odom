#include "research/noise_calibrator.h"
#include <algorithm>
#include <cmath>

namespace trail::research {

    NoiseCalibrator::NoiseCalibrator(double sigmaLInit, double sigmaDInit, CalibrationConfig cfg)
        : sigmaL_(sigmaLInit), sigmaD_(sigmaDInit),
          sigmaLInit_(sigmaLInit), sigmaDInit_(sigmaDInit), cfg_(cfg) {}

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

    void NoiseCalibrator::Update(const std::vector<double> &lidarResiduals,
                                  const std::vector<double> &dopplerResiduals, bool freezeLidar) {
        if (!freezeLidar) {
            const double sigmaLHat = RobustSigma(lidarResiduals);
            sigmaL_ = Smooth(sigmaL_, sigmaLHat, sigmaLInit_);
        }
        const double sigmaDHat = RobustSigma(dopplerResiduals);
        sigmaD_ = Smooth(sigmaD_, sigmaDHat, sigmaDInit_);
    }

}  // namespace trail::research
