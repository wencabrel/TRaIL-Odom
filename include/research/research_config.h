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

    // Phase 2 (Part H / D.1) ablation of TRaIL's adaptive-Doppler-weighting components.
    // Every field defaults to upstream (V4) behaviour. Each variant below is this struct
    // with specific fields flipped -- see docs/DECISIONS.md for the V0-V7 -> field mapping.
    struct AblationConfig {
        bool EnableAlphaReweight = true;   // per-ray softmax reweight (reweightingRadarMeasurement)
        bool EnableGammaReweight = true;   // sphericity-based gamma scaling of radar weights
        bool EnableRadarProx = true;       // RadarFactor_prox, 2 init iterations
        bool EnableZeroVelBoost = true;    // x10 radar weight boost when |v| < 0.01
        double KappaThresh = 5.0;          // weak-axis / reweight-trigger condition number
        double Eta = 2.2;                  // softmax temperature for alpha reweight

        // Found 2026-10-26 (Airfield1, where every adaptive-weighting variant was WORSE
        // than V0's no-reweighting 0.304m -- V4 0.356m, gamma-only V3 0.403m; the phase-2
        // report's "Airfield1 insensitive to every ablation" was a mislabel of its own
        // table). The paper gates the radar boost on radar actually observing the LiDAR-
        // degenerate subspace, stated as cond(Z Z^T) < 30 (docs/FACTS.md F3). Upstream's
        // isRadarSubspaceObservable instead does a numerical-rank check with rel_tol=1e-8
        // (state_manager.cpp), i.e. accepts conditioning up to ~1e8 -- two barely non-
        // parallel radar targets pass, and gamma then multiplies every radar weight by up
        // to ~50x. When on, a window counts as radar-observable only if it ALSO meets the
        // paper's own conditioning bound (RadarCondMax, default = the paper's 30, not a
        // tuned value). Same definition feeds every consumer of degenerate_observable
        // (alpha/gamma/zero-vel boost, and PROXOBS's prox gate). Off by default (exact
        // upstream/V4 behaviour unchanged).
        bool RadarCondGate = false;
        double RadarCondMax = 30.0;

        // Found 2026-10-26, same Airfield1 investigation: V4's extra error over V0 is
        // concentrated in a ~100s stretch where gamma sits at ~30-37 continuously (V4 better
        // than V0 at moderate gamma, much worse there). The paper defines gamma's sphericity
        // on N, "the LiDAR plane normal matrix" = sum n n^T (docs/2609.03561v1.pdf Sec III-G
        // eq. 18 -- the gamma formula itself, 1/max(S, 1e-3), matches the code exactly);
        // the code instead builds it as sum planarity*n n^T (rms.cpp, docs/FACTS.md F1),
        // which down-weights less-planar surfaces and so makes N look more anisotropic than
        // the paper's definition -> smaller S -> larger gamma. When on, the degeneracy
        // detector (kappa, degenerate basis, sphericity -> gamma, H_Ld) uses the paper's
        // unweighted N (RMS::Ntt) instead. Off by default (exact upstream/V4 behaviour).
        bool PaperNormalMatrix = false;

        // Found 2026-10-26, Airfield1 investigation: V4 runs 1-4% slow in exactly the
        // stretch where gamma ~30 lets radar dominate (V0 ~1.00 vs GT chord). Comparing the
        // radar's own per-scan inlier LSQ ego-velocity (raw bag) with the radar-frame
        // velocity implied by V0's trajectory + extrinsic (no GT): x agrees (ratio 0.995
        // Airfield1 / 0.977 Park1) but z is halved (0.487 / 0.491), constant over time --
        // the errors-in-variables (regression-dilution) signature of noisy TI elevation
        // angles; a pure extrinsic pitch error does not fit (it predicts x 0.957 / 0.940).
        // The radar is pitched ~20 deg, so ~0.32|v| lies on its z axis and the boosted radar
        // drags velocity ~9 deg off and ~4% slow. When != 1, every radar target's Doppler is
        // modelled with its elevation component shrunk by lambda (regression calibration):
        // v_r = -(u_x v_x + u_y v_y + lambda u_z v_z). lambda = 0.5 is the measured sensor
        // constant, identical for all sequences. Default 1.0 = exact upstream behaviour.
        double RadarElevShrink = 1.0;

        // Mechanism control for RadarElevShrink (paper tab:mech, "DOWN"). Shrinking u_z by lambda
        // does two things at once: it rescales the radar's vertical mean (debiasing) and cuts the
        // radar's v_z information by lambda^2 (downweighting). When true (and RadarElevShrink != 1),
        // each scan's Doppler model becomes v_r = -(u_x v_x + u_y v_y + u_z (lambda v_z +
        // (1-lambda) v_z*)), v_z* = that scan's own radar-only least-squares v_z under the
        // unshrunk model: the radar-only solution stays v_z* (no debiasing) while the v_z
        // information is lambda^2 as with the shrink. Scans with < 3 usable targets keep the
        // unshrunk model. Default false = RadarElevShrink behaves as before.
        bool RadarElevDown = false;

        // P2 (gain crossover) and P3 (injected-bias pass-through): replace the window's entire
        // adaptive radar gain (alpha-reweight, gamma, zero-vel boost) by a single fixed
        // information scale kappa, applied to every inlier radar target in every window
        // (not gated on degenerate_dim or kappa_thresh): radar_weight[i] = sqrt(FixedKappa),
        // overwriting whatever the adaptive block computed. kappa_i = radar_weight[i]^2, so
        // FixedKappa=1 reproduces the unweighted (radar_weight==1) baseline exactly. Default
        // 0.0 = off, adaptive gain as upstream.
        double FixedKappa = 0.0;

        // P3 (injected-bias pass-through): inject a known scale error on the radar-frame
        // forward (x) velocity component of every target's Doppler model, v_r = -((1+eps) u_x
        // v_x + u_y v_y + u_z v_z), realised the same way as RadarElevShrink (copy the target
        // with x' = (1+eps) x, v_r' = v_r |xyz|/|xyz'|, so the factor's own -xyz'.v/|xyz'|
        // equals that model exactly; the data manager's own targets are untouched). Default
        // 0.0 = off, exact upstream Doppler model.
        double RadarFwdBiasEps = 0.0;

        // NEGATIVE RESULT (2026-10-29): screened on BikeTunnel2 rep1 (0.509 m vs 0.523 m without it,
        // path overshoot unchanged); the apparent scene dependence of lambda in tunnels was
        // floor-multipath ghosts -- see RadarMinBodyHeight. Kept only as a documented, default-off flag.
        // 2026-10-29: the true z attenuation is not scene-constant (vs GT: Airfield1 0.490 ...
        // BikeTunnel2 0.587; fixed 0.5 over-corrects tunnel v_z by 10-17%, which leaks into forward
        // speed through the ~20 deg radar pitch). It tracks the radar's own elevation geometry:
        // lambda = AdaptiveElevA - AdaptiveElevB * [M^-1]_zz, M = mean(u u^T) over the window's
        // targets, [M^-1]_zz smoothed with time constant AdaptiveElevTauS. One global model,
        // validated leave-one-sequence-out (docs/DECISIONS.md 2026-10-29). When true it replaces
        // the fixed RadarElevShrink (which stays the fallback for < 3 targets). false = upstream.
        bool AdaptiveElevShrink = false;

        // 2026-10-29: radar targets that appear BELOW the vehicle are floor-multipath ghosts with
        // biased Doppler (vs GT, BikeTunnel2 targets with body-frame height < 0 read 9-21% fast; they
        // are 15-20% of tunnel targets, 0-5% elsewhere). Offline, dropping them takes the BikeTunnel2
        // radar velocity slope x 1.019 -> 0.998, z 1.165 -> 0.998, Airfield1 unchanged (0% dropped).
        // When > -1e9: targets whose body-frame height (SO3_RtoB * p + POS_RinB).z is below this are
        // dropped before the incremental optimization. -1e9 (default) = off = upstream.
        double RadarMinBodyHeight = -1e9;
        double AdaptiveElevA = 0.663;
        double AdaptiveElevB = 0.0127;
        double AdaptiveElevTauS = 5.0;

        // Found 2026-10-26, BikeTunnel1 investigation: the return leg runs 3-7% faster than
        // an accurate radar (0.98-1.00 x GT) for ~90 s while the outbound leg is fine; the
        // LiDAR is blind along the tunnel axis on both legs. Logging showed ba = bg = 0 in
        // every window: upstream never optimizes the IMU biases (OPT_BA/OPT_BG absent from
        // every incremental solve, so AddAcceBiasPriori marks them constant), although the
        // paper states the optimization variables are "the active B-spline control points
        // ... together with the IMU biases" (Sec. III-C). An unmodelled body-frame bias plus
        // the fixed gravity error can cancel on one heading and add on the other. When on,
        // OPT_BA|OPT_BG are added to all three incremental solves, using upstream's own bias
        // priors / filters (random walk from the config). Off by default (exact upstream).
        bool EstimateImuBias = false;

        // Found 2026-10-26, same investigation: with EstimateImuBias the bias still swings
        // across every turnaround and the overshoot remains. Body pitch minus GT path slope
        // drifts ~1.8 deg (BikeTunnel1) and flips at Airfield1's turnaround; static start/end
        // accelerometer at the same spot with reversed heading (BikeTunnel1, 0.44 m apart,
        // 175.7 deg) gives a body-fixed horizontal offset ~(-0.07, -0.37) m/s^2. At a static
        // start that offset is indistinguishable from tilt, so it gets folded into the gravity
        // the paper keeps fixed; it only becomes separable after turning. When on, gravity's
        // direction (fixed norm, upstream's own manifold) is optimized in every window too.
        // Departs from the paper ("kept fixed thereafter"). Off by default (exact upstream).
        bool EstimateGravity = false;

        // Found 2026-10-26, BikeTunnel1: the LiDAR is 1-D degenerate along the tunnel
        // (lambda ~ 0.9 / 80 / 163) yet gamma = 1/S(N) is only ~3.6, because sphericity barely
        // reacts when a single direction is weak; the return leg then runs 3-7% faster than an
        // accurate radar while an attitude/gravity error leaks into the forward axis. When on,
        // gamma = sqrt(lambda_{d+1} / lambda_min) (d = degenerate_dim; lambda_{d+1} = weakest
        // non-degenerate eigenvalue), clamped to [1, 1/S_min]: the radar boost that brings the
        // weakest LiDAR direction's information up to the weakest well-constrained direction's
        // (information scales with weight^2, FACTS F9). No tuned constants; same rule for every
        // sequence. Departs from the paper's eq. 18. Off by default (exact upstream).
        bool GammaInfoEqualize = false;

        // Found 2026-10-28 while investigating BikeTunnel2's stall (docs/DECISIONS.md): live gdb
        // backtraces of the hung trail_node showed it inside Estimator::Solve() (dense Schur/Dogleg;
        // Estimator::DefaultSolverOptions() leaves max_num_iterations and max_solver_time_in_seconds
        // at Ceres's unbounded defaults) and inside ns_ctraj::MarginalizationInfo::Create. When > 0,
        // every Estimator::Solve call (PreOptimization, the ICP solves, the others sharing
        // DefaultSolverOptions/_ICP/_init) gets ceres::Solver::Options::max_solver_time_in_seconds
        // set to this value. 0.0 = exact upstream.
        // NEGATIVE RESULT: this did NOT fix the stall (BikeTunnel2 rep1 froze at the same point).
        // The backtraces only showed where a runaway window happened to be caught; the cause is the
        // incremental window growing without bound during a radar gap -- see MaxWindowS below.
        // Kept only as a documented, default-off flag.
        double SolverTimeCapS = 0.0;

        // 2026-10-28 (BikeTunnel2): IncrementalOptimization returns early WITHOUT advancing
        // sTime whenever radar targets/s < 10, so during a radar gap the next window keeps
        // growing (measured: 1.1 s -> 5 s -> 10 s -> 43.6 s, 4360 IMU samples, 436 scans) and
        // processing it takes longer than the next one takes to fill -- unbounded. When > 0:
        // eTime is clamped to sTime + MaxWindowS, and the radar-rate early return is skipped
        // once the window has reached MaxWindowS (wait at most that long for radar, then
        // proceed with whatever radar exists). 0.0 = exact upstream behaviour.
        double MaxWindowS = 0.0;

        // 2026-12-25 (V4 BikeTunnel1 rep501): upstream keeps whatever a window's solves leave
        // in the spline knots -- there is no sanity check (state_manager.cpp: on a failed ICP
        // loop it only increments fail_cnt_). That run's saved splines.json had ONE position
        // knot at ~155 km (neighbours ~17 m), which poses.txt (sampled from the final spline
        // at shutdown, trail.cpp Save()) shows as 7 poses up to 122 km away. When > 0: the
        // window's position and SO3 knots are snapshotted right after the knot extension; after
        // the window's last solve, if any position knot is non-finite or moved by more than
        // this many metres from its snapshot, or any SO3 knot is non-finite, ALL knots are
        // restored to the snapshot (the window's result is discarded) and a [KNOT-GUARD]
        // warning is logged. 0.0 = off, exact upstream behaviour.
        double KnotGuardMaxStepM = 0.0;


        // Found 2026-10-16 investigating Airfield1's ~2x ATE gap vs the paper's Table I/III
        // (0.354m ours vs 0.183m paper, V4/V5 alike): state_manager.cpp's radar inlier
        // filter (~line 1385) computes a per-target inlier/outlier split using LIN_VEL (a
        // velocity estimate from the IMU-propagated spline AFTER the initial solve, used at
        // lines 1372-1383) -- a materially better estimate than the crude pre-solve
        // closed-form Doppler-only LSQ `xVec` (lines 1332-1344, no IMU/prior information at
        // all). But the decision to DISCARD that classification and fall back to using
        // every unfiltered radar target (`inlier_radarData = radarData`) is gated only on
        // `xVec.norm() < 0.01` -- not on whether the LIN_VEL-based classification itself
        // found anything usable. The log message text ("inlier count < outlier count or
        // unreasonable radar estimated velocity") describes a second condition that is
        // never actually checked in code; `inlier_count`/`outlier_count` are computed
        // (lines 1352-1383) but never read again. Net effect: whenever the crude raw
        // Doppler-only estimate happens to look small -- which measured directly, happens
        // on Airfield1 at roughly double the rate of Park1 (2134 vs 1106 occurrences per
        // run, tracking that sequence's higher fraction of slow/turning motion, not a
        // radar-geometry defect -- Airfield1's radar scans are actually BETTER conditioned,
        // median cond(BtB) 32.8 vs Park1's 96.9, more points/scan too) -- a perfectly good,
        // better-informed classification gets thrown away and replaced with raw, unfiltered
        // Doppler returns feeding directly into the main radar factors AND the alpha/gamma
        // adaptive reweighting (both operate on `inlier_radarData`, state_manager.cpp:1491-
        // 1707), exactly in the low-SNR near-zero-velocity regime where that matters most.
        // This flag makes the fallback instead trigger only when the LIN_VEL-based
        // classification itself found zero usable inliers (a genuine full rejection, the
        // one case where falling back to unfiltered data is actually the only option) --
        // not merely because the earlier, strictly-worse raw estimate looked small. Off by
        // default (exact upstream behaviour unchanged).
        bool FixRadarFilterFallback = false;

        // Found 2026-10-16, refining V5's full removal of RadarFactor_prox (a real win on
        // BikeTunnel1, docs/DECISIONS.md: 1.688m vs V4's 2.067m -- but it changes nothing
        // on Park1/Airfield1, where prox either doesn't engage or its effect there isn't
        // the dominant factor). prox's own purpose (its inline comment: "help ICP to
        // converge when there is large initial misalignment" along directions LiDAR can't
        // constrain) only makes sense when radar ALSO can't constrain that direction --
        // state_manager.cpp already computes exactly that check for the alpha-reweight gate
        // (isRadarSubspaceObservable), but prox's own gate never consulted it, applying
        // uniformly whenever degenerate_dim>0 regardless of whether radar already has that
        // direction covered. When radar DOES cover it, prox pulls the solve toward a
        // separate, possibly-stale prior-velocity target that actively fights the
        // radar-informed answer instead of substituting for missing information. This flag
        // gates prox on `degenerate_dim > 0 && !degenerate_observable` (radar-uncovered
        // degeneracy only) instead of `degenerate_dim > 0` alone -- prox keeps doing its
        // stated job exactly where it's needed, and stops fighting good radar information
        // everywhere else. Off by default (exact upstream/V4 behaviour unchanged).
        bool FixRadarProxObservabilityGate = false;

        // Found 2026-10-16 investigating Airfield1's ~2x ATE gap vs the paper, after the
        // reweighting/calibration/filter/loop-closure angles were all ruled out:
        // KNNDataAssociation's (state_manager.cpp:465-770) plane-fit acceptance threshold
        // (`plane_point_res_thresh`, default 0.1m: a candidate point is accepted only if
        // ALL 5 of its nearest map neighbours lie within 0.1m of the locally fitted plane)
        // is hardcoded at every call site in IncrementalOptimization, not config-driven,
        // not adaptive to local point density. Measured directly (not assumed): Airfield1's
        // raw LiDAR scans have both fewer points (median 10407/scan vs Park1's 12095, a
        // rosbag2 topic read, 100 scans each) AND far sparser local spacing (mean
        // nearest-neighbour distance 0.084m vs Park1's 0.052m, ~60% sparser -- 2500-sample
        // brute-force NN check on both sequences' raw scans). With neighbours spread this
        // much wider on real (non-perfectly-flat) ground, the same fixed 0.1m residual
        // threshold rejects a higher fraction of otherwise-valid plane candidates on
        // Airfield1 purely because of point sparsity, not genuine surface non-planarity --
        // reducing the number and quality of LiDAR correspondences feeding both the ICP and
        // the main window solve. This flag scales `plane_point_res_thresh` (already a
        // parameter of KNNDataAssociation, just always called with its 0.1m default) by
        // `PlaneResThreshScale`, applied at both IncrementalOptimization call sites
        // (state_manager.cpp:1641, 1720). Default 1.0 = exact upstream behaviour (0.1m).
        // The test value (~1.6) is DERIVED from the measured sparsity ratio above
        // (0.084/0.052), not a guessed constant.
        double PlaneResThreshScale = 1.0;

        static AblationConfig FromEnvironment();
    };

    // Phase 4 (Part H / D.1) calibration: noise variance-component estimation (E.2,
    // "CAL") and the robust Doppler loss fix (E.4, "ROB" / fact F10). Both default to
    // upstream (V4) behaviour: no calibration, and the Cauchy loss stays unused (passed
    // as nullptr) exactly as the upstream bug does.
    //
    // CAL is BATCH, not per-window online (a deviation from the guideline's literal
    // Part E.2 steps 4-5 spec) -- see noise_calibrator.h's header comment for why: the
    // per-window online version was built, smoke-tested, and found to diverge
    // catastrophically (ATE 7-78m vs V4's ~1-2m) due to a redundancy-free MAD estimator
    // collapsing on small per-window residual counts. A first attempted fix (tighter
    // clamp) did not resolve it either, so the whole per-window approach was replaced.
    struct CalibrationConfig {
        bool EnableNoiseCalibration = false;    // CAL: E.2 variance component estimation
        bool EnableRobustDopplerLoss = false;   // ROB: E.4, the F10 fix
        double RobustLossScale = 2.0;           // Cauchy c, in whitened units (E.4)
        int WarmupWindows = 1000;               // ~20s at the default 50Hz incremental-opt rate
        int MinPooledSamples = 200;              // below this, keep the initial sigma unchanged
        double ClampMin = 0.3, ClampMax = 3.0;  // sanity bounds on the single pooled estimate, relative to initial
        // E.2 guard: exclude LiDAR residuals from windows with kappa above this. The
        // guideline's own kappa_thresh=5 (same constant as the reweight trigger, F2) is
        // NOT usable here: measured empirically on Park1, kappa is NEVER below 24 (min
        // 24.4 over 751 windows) -- with threshold=5 the guard excludes every single
        // window, so sigma_L never calibrates at all, leaving CAL only able to touch
        // Doppler (the less-miscalibrated sensor per Part G/the toy simulation). This
        // IS the intended, safe behaviour, not a bug to route around: we tried disabling
        // the guard (FreezeKappaThresh=1e9) and root-caused why that is actively harmful,
        // not just "didn't help" -- see the full writeup in docs/OPEN_QUESTIONS.md.
        // Summary: BikeTunnel1 (and, less severely, Park1) are near-degenerate LiDAR
        // geometries throughout (kappa measured up to 8512, never below ~24 anywhere on
        // Park1), which is exactly the condition the guard exists to exclude. With the
        // guard disabled, pooling residuals from these degenerate windows inflated
        // sigma_L to the clamp ceiling (3x initial, confirmed via calib.csv on a
        // diagnostic run -- both sigma_L and sigma_D froze at exactly ClampMax, meaning
        // the raw unclamped MAD estimate was even larger), globally deflating LiDAR
        // weight including in the directions that most need trust. A properly-powered
        // 10-rep comparison (results/summaries/eval_traj.csv, variant=CAL) then showed
        // catastrophic ATE with the guard disabled: ~120m mean on BikeTunnel1 (vs V0's
        // ~26m, V4's ~2m) and ~8m on Park1 (vs V0's ~4m, V4's ~0.8m). Reverted to the
        // literal guideline value; CAL therefore only ever calibrates Doppler on this
        // dataset, which is the safe, non-catastrophic, and honestly-weaker form of H1
        // that the 10-rep comparison should be re-run against.
        double FreezeKappaThresh = 5.0;
        std::string LogPath;                    // E.2 step "log every update"; empty = off

        static CalibrationConfig FromEnvironment();
    };

    // Phase 5 (Part H / D.1) HARD and SOFT degenerate-direction-aware LiDAR weighting,
    // applied per-residual in the main window's LiDAR point-to-plane factors
    // (src/core/state_manager.cpp's IncrementalOptimization). See
    // include/research/degeneracy_aware_lidar_weight.h for the mechanism and the two
    // substitutions this already went through: HARD's guideline label is DR-LRIO, but
    // DR-LRIO's paper contains no explicit degenerate-direction projection to
    // re-implement, substituted for Zhang, Kaess & Singh 2016's hard thresholding; and an
    // earlier implementation placed both at AlignPointToPlane's GenZ-ICP loop, which turned
    // out to run only ~9 times per sequence (a brief bootstrap, not continuously) --
    // rebuilt at this location instead. Both default to upstream behaviour: every LiDAR
    // residual's weight is unchanged unless explicitly enabled and the window is degenerate.
    struct IcpDegeneracyConfig {
        bool EnableHard = false;   // Zhang, Kaess, Singh 2016-style hard projection (adapted)
        bool EnableSoft = false;   // Hatleskog & Alexis 2024-style smooth attenuation (adapted)
        // Both reuse AblationConfig::KappaThresh (the same ratio-based condition-number
        // criterion used throughout this project, Part E.1) for degeneracy classification,
        // rather than Zhang et al.'s own absolute lambda_min or a separately-tuned value --
        // see docs/DECISIONS.md for the calibration status of this choice.

        static IcpDegeneracyConfig FromEnvironment();
    };

    // Phase 5 (Part H / D.1 / E.3) NUIS-c: nuisance-shift LiDAR model with a constant
    // sigma_amb (one scale per weak axis, same value every window -- the profile-likelihood
    // estimate that makes this "OURS" instead is Phase 5's later, more sophisticated step,
    // deferred). Adds a per-window shift parameter delta in R^d along the degenerate
    // subspace U_d^W rather than discarding or down-weighting LiDAR information (contrast
    // with HARD/SOFT above, which reduce the residual weight directly). Off by default --
    // upstream LiDAR factors unchanged unless enabled and the window is degenerate.
    struct NuisanceConfig {
        bool Enable = false;
        // sigma_amb -> 0 recovers the standard (undeflected) factor; sigma_amb -> infinity
        // recovers HARD's full projection (Part E.3). No principled per-platform value is
        // derivable without the profile-likelihood procedure (OURS). Two placeholders tried
        // and REJECTED by real multi-rep data before this one: 0.1m caused ATE into the tens
        // of thousands of metres (single-rep check); 0.01m (reasoned as "a few x sigma_L",
        // NEVER actually tested at that exact value before being set as the default -- a
        // real process mistake, caught only because it was tested afterward) caused ATE in
        // the THOUSANDS of metres across all 3 Park1 reps. 0.0001m is stable end-to-end
        // (full-run trajectory length 184.8m vs Park1's real ~180m), but real multi-rep ATE
        // at this value is still far from the actual baseline regardless of how delta is
        // handled at marginalization time (Schur-complement vs ceres::RemoveParameterBlock
        // both tested, both ~13-17m on Park1, statistically indistinguishable -- see
        // state_manager.cpp's marginalization step). A 2026-10-15 isolation run (CALROBP:
        // CAL+ROB on the V0P base, NO delta mechanism at all) showed ATE ~13.8m with zero
        // NUIS code involved, meaning CAL+ROB's own behaviour -- not delta or its
        // marginalization treatment -- accounts for essentially the whole gap. The real
        // baseline for comparison is the TRaIL-Odom paper's own Table III full-method
        // number (docs/2609.03561v1.pdf p.7): Park1 ATE 1.010m, reproduced by this repo's
        // unmodified V4 at 0.82m mean (10+3 reps) -- NOT the ~2.5m V0P ablation construct
        // used in earlier comparisons, which is an internal alpha/gamma-only variant, not
        // the paper's baseline. UNKNOWN -- needs Ken; see docs/OPEN_QUESTIONS.md.
        double SigmaAmb = 0.0001;

        // Part E.3 "OURS": instead of the constant SigmaAmb above, estimate sigma_amb per
        // window per weak axis from a profile likelihood of the LiDAR cost itself (see
        // research/ambiguity_profiler.h) -- no hand-picked constant, derived from data each
        // window. Off by default (uses the constant SigmaAmb). When on, SigmaAmb above is
        // only the fallback used for the very first degenerate window (no previous
        // estimate yet) or if the degenerate dimension changes between windows.
        bool UseProfileLikelihood = false;
        double ProfileLikelihoodStep = 0.05;       // h, Part E.3
        double ProfileLikelihoodSigmaMin = 0.005;  // sigma_min, Part E.3
        double ProfileLikelihoodSigmaMax = 1.0;    // sigma_max, Part E.3
        // Diagnostic CSV (window end-time, axis, sigma_amb, unbounded) -- empty = off.
        // spdlog is globally set to warn level (main.cpp:27), so spdlog::info has no
        // visibility into real per-window sigma_amb values; this is the only way to
        // actually see what the profile likelihood is estimating on real data.
        std::string ProfileLikelihoodLogPath;

        static NuisanceConfig FromEnvironment();
    };

    // Phase 5-adjacent (Part D.1/H), added 2026-10-16 investigating Airfield1's ~2x ATE
    // gap vs the paper, after exhausting every reweighting/calibration/filter/loop-closure
    // angle on the EXISTING architecture: upstream only ever uses radar for Doppler
    // velocity residuals (AddRadarMeasurement) -- it never uses a radar target's own 3D
    // position as a position/mapping constraint the way e.g. DR-LRIO does. On a sequence
    // where radar carries nearly all the accuracy (paper's own Table I: LiDAR-only ATE
    // 9.627m vs full-method 0.183m on Airfield1) and LiDAR geometry is severely degenerate
    // (median kappa 270, dim=2 almost every window), adding radar's spatial information --
    // not just its Doppler information -- to the map constraint is a genuinely different
    // mechanism, not a reweighting variant. Implemented by reusing the EXISTING local map
    // and point-to-plane factor machinery exactly (state_manager.cpp's
    // RadarPointMapAssociation mirrors KNNDataAssociation's K-NN + plane-fit + quality
    // gate, AddLiDARPointToPlaneFactor is called unchanged) -- radar targets are just
    // another point source for the same map, not a new factor type. Off by default (exact
    // upstream behaviour unchanged).
    struct RadarMapConfig {
        bool Enable = false;
        // No principled per-platform radar 3D position accuracy is available (the TI
        // mmWave CORAL loader does not carry SNR/confidence into RadarTarget, fact F15,
        // docs/FACTS.md) -- mmWave radar lateral/angular position accuracy is well known
        // to be far worse than LiDAR's (several cm to decimeters at typical ranges,
        // vs LiDAR's few mm), so this MUST be weighted far more loosely than
        // Configor::Prior::LiDARWeight (500, i.e. sigma_L=2mm). Default below (weight=5,
        // i.e. sigma~0.2m) is a reasoned, NOT yet tested, starting point -- test before
        // treating as validated, per this project's own established NUIS sigma_amb
        // mistake (research_config.h's NuisanceConfig history) of setting a
        // reasoned-not-tested value as a default.
        double Weight = 5.0;

        static RadarMapConfig FromEnvironment();
    };

    struct ResearchConfig {
        // Per-window CSV diagnostic log (E.1 degeneracy detector output: kappa,
        // degenerate_dim, sphericity, eigenvalues). Off by default -- upstream behaviour.
        bool EnableScanLog = false;
        std::string ScanLogPath;

        // Per-window wall-clock cost CSV (research::WindowLogger). Off by default.
        bool EnableWindowLog = false;
        std::string WindowLogPath;

        // Per-window velocity + covariance CSV (Part E.5, Phase 3). Off by default --
        // ceres::Covariance is expensive, never run unless explicitly requested.
        bool EnableCovarianceLog = false;
        std::string CovarianceLogPath;
        bool CovarianceUseDenseSvd = false;  // Part E.5: DENSE_SVD for validation, SPARSE_QR for runs

        AblationConfig Ablation;
        CalibrationConfig Calibration;
        IcpDegeneracyConfig IcpDegeneracy;
        NuisanceConfig Nuisance;
        RadarMapConfig RadarMap;

        // Reads TRAIL_RESEARCH_SCAN_LOG_PATH, TRAIL_RESEARCH_COVARIANCE_LOG_PATH (+
        // TRAIL_RESEARCH_COVARIANCE_DENSE_SVD), the TRAIL_RESEARCH_ABLATION_*, and the
        // TRAIL_RESEARCH_CALIBRATION_* variables from the environment. Every field stays
        // at its default (upstream behaviour, zero overhead) unless set.
        static ResearchConfig FromEnvironment();
    };

}  // namespace trail::research

#endif  // TRAIL_RESEARCH_CONFIG_H
