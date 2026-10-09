// Online noise variance-component estimation (Part E.2, Phase 4, H1).
//
// Scope: calibrates sigma_L (LiDAR point-to-plane) and sigma_D (Doppler) only -- the two
// sensors H1 is actually about (the alpha/gamma reweighting under investigation is
// radar/LiDAR-only). Gyro/accel noise is left at its configured value; Part E.2's general
// redundancy-based estimator (requiring per-group Jacobians + posterior covariance) was
// not needed for L/D since the guideline specifies the simpler, redundancy-free MAD
// estimator for exactly these two groups ("For L and D use a robust version instead:
// 1.4826*MAD of e_g").
#ifndef TRAIL_RESEARCH_NOISE_CALIBRATOR_H
#define TRAIL_RESEARCH_NOISE_CALIBRATOR_H

#include <vector>
#include <fstream>
#include "research/research_config.h"

namespace trail::research {

    class NoiseCalibrator {
    public:
        NoiseCalibrator(double sigmaLInit, double sigmaDInit, CalibrationConfig cfg);

        // Part E.2: "log every update". No-op if path is empty.
        void OpenLog(const std::string &path);

        // residuals: physical-unit (unweighted) residuals for this window. freezeLidar:
        // Part E.2 guard -- skip the LiDAR update this window if the scan is degenerate
        // (a correlated association error would otherwise bias sigma_L).
        void Update(double windowEndTime, const std::vector<double> &lidarResiduals,
                    const std::vector<double> &dopplerResiduals, bool freezeLidar);

        double SigmaL() const { return sigmaL_; }
        double SigmaD() const { return sigmaD_; }

    private:
        static double RobustSigma(const std::vector<double> &residuals);
        double Smooth(double sigmaPrev, double sigmaHat, double sigmaInit) const;

        double sigmaL_, sigmaD_;
        const double sigmaLInit_, sigmaDInit_;
        const CalibrationConfig cfg_;
        std::ofstream logFile_;
    };

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_NOISE_CALIBRATOR_H
