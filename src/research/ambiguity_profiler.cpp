#include "research/ambiguity_profiler.h"

#include <algorithm>
#include <cmath>

namespace trail::research {

    ProfileLikelihoodResult ProfileLikelihoodSigmaAmb(
        const std::function<double(double)> &costAt,
        double h,
        double sigmaMin,
        double sigmaMax,
        double chiSqThresh95_1dof) {

        const double c0 = costAt(0.0);

        const std::array<double, 6> s = {-3.0 * h, -2.0 * h, -1.0 * h, 1.0 * h, 2.0 * h, 3.0 * h};
        std::array<double, 6> delta{};
        for (std::size_t i = 0; i < s.size(); ++i) {
            delta[i] = costAt(s[i]) - c0;
        }

        double maxOkAbsS = 0.0;
        for (std::size_t i = 0; i < s.size(); ++i) {
            if (delta[i] < chiSqThresh95_1dof) {
                maxOkAbsS = std::max(maxOkAbsS, std::abs(s[i]));
            }
        }

        // "if c(s) is still under the threshold at +-3h, set sigma_amb,i = sigma_max and
        // flag the scan as unbounded" -- indices 0 (-3h) and 5 (+3h).
        const bool unbounded = (delta[0] < chiSqThresh95_1dof) || (delta[5] < chiSqThresh95_1dof);

        ProfileLikelihoodResult result;
        if (unbounded) {
            result.sigmaAmb = sigmaMax;
            result.unbounded = true;
        } else {
            result.sigmaAmb = std::max(maxOkAbsS / 1.96, sigmaMin);
            result.unbounded = false;
        }
        return result;
    }

}  // namespace trail::research
