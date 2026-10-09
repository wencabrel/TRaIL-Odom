// Posterior covariance / velocity Jacobian helpers (Part E.5, Phase 3, H2).
#ifndef TRAIL_RESEARCH_POSTERIOR_TOOLS_H
#define TRAIL_RESEARCH_POSTERIOR_TOOLS_H

#include <Eigen/Dense>
#include "ctraj/core/spline_bundle.h"
#include "config/configor.h"

namespace trail::research {

    using RdSplineType = ns_ctraj::SplineBundle<Configor::Prior::SplineOrder>::RdSplineType;

    // World-frame velocity Jacobian d(v)/d(knot) at time t, for the 4 (cubic) knots that
    // influence the spline's value there. Returns a 3x12 matrix (3 x (3*4), one 3x3
    // identity block per knot scaled by that knot's scalar Jacobian weight) and the index
    // of the first affected knot via start_idx, matching the layout
    // AddRdKnotsData/paramBlockVec use elsewhere in this codebase.
    Eigen::MatrixXd VelocityJacobian(const RdSplineType &spline, double t, std::size_t &start_idx);

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_POSTERIOR_TOOLS_H
