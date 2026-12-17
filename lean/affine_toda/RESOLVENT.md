# Theorem index for milestone 7

The 201 public theorems below are grouped by namespace. The numbers are declaration lines. See the [guide](RESOLVENT_GUIDE.md) for the assumptions and the [audit](audit-resolvent.txt) for the proof dependencies.

```lean
import TodaResolvent

#check Toda.Regular.all_closed
#check Toda.Pais.jost_pais_charge
#check Toda.Riesz.continuation
#check Toda.Isolated.net_count
```

## Toda.Contour (3)

| Module | Theorems |
|---|---|
| [Contour](TodaResolvent/Contour.lean) | spheres (16), local_form (24), order (42) |

## Toda.HalfPlane (34)

| Module | Theorems |
|---|---|
| [AnalyticEstimates](TodaResolvent/AnalyticEstimates.lean) | integrable (15), absorb (32), modulate (39), remainder (42) |
| [AnalyticLift](TodaResolvent/AnalyticLift.lean) | value (19), slope_mem (31), differentiable (49) |
| [AnalyticTails](TodaResolvent/AnalyticTails.lean) | unscaled (13), left_U (19), right_U (23), continuous_U (32), bounded_U (39), bounded_W (43), x_right_U (49) |
| [AnalyticVary](TodaResolvent/AnalyticVary.lean) | spatial (24), variation (32), profile_expr (58), vary_profile (74) |
| [AnalyticWave](TodaResolvent/AnalyticWave.lean) | weighted (13), left (28), right (41) |
| [AnalyticClassical](TodaResolvent/AnalyticClassical.lean) | mixed (15), second_analytic (34), smooth_coeff (42), from_expr (58), classical (74) |
| [AnalyticProfile](TodaResolvent/AnalyticProfile.lean) | left_profile (28), right_profile (40) |
| [AnalyticCenter](TodaResolvent/AnalyticCenter.lean) | decays (14), right_W (21), in_derivative (27), out_derivative (40), center (53) |
| [AnalyticChannels](TodaResolvent/AnalyticChannels.lean) | channels (13) |

## Toda.Isolated (4)

| Module | Theorems |
|---|---|
| [SpectralGraph](TodaResolvent/SpectralGraph.lean) | graph (18) |
| [Spectral](TodaResolvent/Spectral.lean) | product (28), net_count (42) |
| [SpectralInverse](TodaResolvent/SpectralInverse.lean) | inverse (12) |

## Toda.Pais (47)

| Module | Theorems |
|---|---|
| [PaisKernel](TodaResolvent/PaisKernel.lean) | split_green (27), strict (33), unit_lower (41), volterra_det (51), solve_eq (56), solve_unique (60), mesh_det (69) |
| [PaisHadamard](TodaResolvent/PaisHadamard.lean) | hadamard (11) |
| [PaisCut](TodaResolvent/PaisCut.lean) | opposite_split (14), halves (29), commute_cut (38), dual_eq (56), pair (80) |
| [PaisGronwall](TodaResolvent/PaisGronwall.lean) | ordered_sum (14), gronwall (49) |
| [PaisWronskian](TodaResolvent/PaisWronskian.lean) | wr_entry (30), wr_matrix (40), mesh_ratio (50) |
| [PaisStability](TodaResolvent/PaisStability.lean) | stability (14) |
| [PaisLimit](TodaResolvent/PaisLimit.lean) | wr_limit (36), limit_ratio (43), jost_pais (51) |
| [PaisBar](TodaResolvent/PaisBar.lean) | jost_pais_bar (15) |
| [PaisFredholm](TodaResolvent/PaisFredholm.lean) | series (21), absolute (47), fredholm_limit (52), fredholm_ratio (62) |
| [PaisGreen](TodaResolvent/PaisGreen.lean) | sampled_kernel (26), free_split (36), volterra_entry (47), recurrence (58) |
| [PaisResidual](TodaResolvent/PaisResidual.lean) | left_error (34), right_error (39), moment_left (73), moment_right (79) |
| [PaisBasis](TodaResolvent/PaisBasis.lean) | dual_table (26), jost_pais_basis (37), jost_pais_charge (43) |
| [PaisBounds](TodaResolvent/PaisBounds.lean) | kernel_bound (19), order_bound (32), small_orders (47) |
| [PaisHolomorphic](TodaResolvent/PaisHolomorphic.lean) | diff_order (26), analytic_series (44) |
| [PaisConsistency](TodaResolvent/PaisConsistency.lean) | consistent (45), consistent_limit (98) |
| [PaisMajorant](TodaResolvent/PaisMajorant.lean) | majorant (12), bounded_orders (36) |

## Toda.Regular (38)

| Module | Theorems |
|---|---|
| [RegularShape](TodaResolvent/RegularShape.lean) | rate_info (19), dispersion (31), rate_ne (36), X_zero (45), at_zero (65), partner (70) |
| [RegularMatch](TodaResolvent/RegularMatch.lean) | W_eq (15), out_info (31), match_bound (48), match_self (63) |
| [RegularSolve](TodaResolvent/RegularSolve.lean) | as_wave (17), wave_sol (28), scale_sol (47), difference (57), profile_smooth (69), outgoing_sol (76) |
| [RegularDivide](TodaResolvent/RegularDivide.lean) | divide_off (19), divide_analytic (27), derive_zero (32), divide_sol (53) |
| [RegularFamily](TodaResolvent/RegularFamily.lean) | profile_an (33), limits (40), assemble (54) |
| [RegularNumerator](TodaResolvent/RegularNumerator.lean) | cancel (20), growing_sol (24), nz_off (50), remainder (55) |
| [RegularTails](TodaResolvent/RegularTails.lean) | representatives (14) |
| [RegularLimit](TodaResolvent/RegularLimit.lean) | vanish (15), normalized (28) |
| [RegularBound](TodaResolvent/RegularBound.lean) | matched (14), bound (30), translation (35), ordinary (39) |
| [RegularChannels](TodaResolvent/RegularChannels.lean) | regular (24), simultaneous (52) |
| [RegularReal](TodaResolvent/RegularReal.lean) | real_closed (20), all_closed (25) |

## Toda.Riesz (67)

| Module | Theorems |
|---|---|
| [RieszContour](TodaResolvent/RieszContour.lean) | integrate_apply (35), integrate_map (40), zero_moment (46), puncture (52), weight (58), regular (64) |
| [RieszJacobi](TodaResolvent/RieszJacobi.lean) | det_smooth (19), line_one (29), line_det (45), jacobi (51), jacobi_limit (62) |
| [RieszBirman](TodaResolvent/RieszBirman.lean) | eigen (22), solution (42), perturbed (61), konno_meromorphic (71) |
| [RieszFix](TodaResolvent/RieszFix.lean) | recurrence (14), annihilate (27), fixes (40) |
| [RieszRankOne](TodaResolvent/RieszRankOne.lean) | update_formula (15), update_ne (45), distinct_updates (57) |
| [RieszShift](TodaResolvent/RieszShift.lean) | pointwise (15), step (26) |
| [RieszFinite](TodaResolvent/RieszFinite.lean) | affine_deriv (21), affine_det (25), affine_log (28), ratio (34), ratio_near (43), finite_log (49), finite_limit (60) |
| [RieszFredholm](TodaResolvent/RieszFredholm.lean) | fredholm (16), isolated (34) |
| [RieszUpdate](TodaResolvent/RieszUpdate.lean) | mer_product (19), mer_value (30), regular_update (41) |
| [RieszSpectral](TodaResolvent/RieszSpectral.lean) | regular_circles (15), vanishing (29), descend (50), spectral (60) |
| [RieszConvergence](TodaResolvent/RieszConvergence.lean) | embedded_trace (19), log_trace (33) |
| [RieszWoodbury](TodaResolvent/RieszWoodbury.lean) | woodbury (17), comparison (28), auxiliary_log (34) |
| [RieszLocal](TodaResolvent/RieszLocal.lean) | regular_point (15), choose_update (21), local_inverse (44) |
| [RieszBlock](TodaResolvent/RieszBlock.lean) | first_moment (25), first_action (30), acts (37), kills (52), restricted (66) |
| [RieszCompact](TodaResolvent/RieszCompact.lean) | compression (19), compact_inverse (41) |
| [RieszInvariant](TodaResolvent/RieszInvariant.lean) | intertwines (14), radius (22) |
| [RieszPole](TodaResolvent/RieszPole.lean) | pole_moments (15) |
| [RieszWeak](TodaResolvent/RieszWeak.lean) | tower_graph (19), weak_spectral (25), weak_block (32), jordan_rank (37) |
| [RieszContinuation](TodaResolvent/RieszContinuation.lean) | continuation (14) |
| [RieszResolvent](TodaResolvent/RieszResolvent.lean) | analytic_birman (21), resolvent_regular (28), resolvent_isolated (43) |
| [RieszOrder](TodaResolvent/RieszOrder.lean) | powers (14), nilpotence_order (31) |

## Toda.Trace (8)

| Module | Theorems |
|---|---|
| [Trace](TodaResolvent/Trace.lean) | fixed (26), finite (32), rank (43) |
| [TraceIntegral](TodaResolvent/TraceIntegral.lean) | circle_map (16), residue (25) |
| [TraceBasis](TodaResolvent/TraceBasis.lean) | basis_limit (23) |
| [TraceCount](TodaResolvent/TraceCount.lean) | multiplicity (17), count (37) |
