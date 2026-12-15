# Theorem index for milestone 6

The 254 declarations below match the Viking [axiom report](audit-fluctuation.txt). Numbers in parentheses give the source line in each linked module. Modules within a namespace follow import order. For the mathematical scope, see the [guide](FLUCTUATIONS.md).

```lean
import TodaFluctuation

#check Toda.Cyclic.bound_iff
#check Toda.Pair.threshold_block
#check Toda.Jost.ratio
#check Toda.Multiplicity.spectral_count
```

## Toda.Probe

| Module | Public theorems |
|---|---|
| [Linearize](TodaFluctuation/Linearize.lean) | `smooth_sub` (16), `smooth_div` (20), `temporal` (28), `twice_mul` (67), `linearize` (76) |
| [Probe](TodaFluctuation/Probe.lean) | `subsets` (27), `separate` (66), `at_rest` (80), `regular` (88) |
| [Matrix](TodaFluctuation/Matrix.lean) | `symmetric` (18), `apply_matrix` (27), `lift_equation` (38), `homogeneous` (50) |
| [Incident](TodaFluctuation/Incident.lean) | `smooth_tau` (14), `incident` (25) |
| [Variation](TodaFluctuation/Variation.lean) | `smooth_mul` (21), `smooth_add` (27), `twice_add` (33), `vary_add` (38), `vary_mul` (49) |
| [VariationWave](TodaFluctuation/VariationWave.lean) | `smooth_const` (13), `fixed` (17), `scale` (21), `exponential` (26), `differentiated` (65) |

## Toda.Cyclic

| Module | Public theorems |
|---|---|
| [Cyclic](TodaFluctuation/Cyclic.lean) | `gap` (24), `energy_sine` (31), `gap_positive` (35), `wrapping` (47), `complementary` (66), `opposite` (89), `conjugate_zero` (94), `threshold_iff` (98) |
| [CyclicDecay](TodaFluctuation/CyclicDecay.lean) | `mem_iff` (45), `growing` (75), `decaying` (84) |
| [CyclicOrder](TodaFluctuation/CyclicOrder.lean) | `interaction` (13), `meromorphic` (44), `orders` (47), `growing_pole` (57), `threshold` (66) |
| [CyclicField](TodaFluctuation/CyclicField.lean) | `physical` (22), `channel_ne` (27), `mode_left` (45), `mode_right` (77), `field_left` (93), `field_right` (99), `field_continuous` (105) |
| [CyclicExample](TodaFluctuation/CyclicExample.lean) | `a4_energy` (34), `a4_threshold` (39), `a4_growth` (58) |
| [CyclicIndependent](TodaFluctuation/CyclicIndependent.lean) | `independent` (12) |
| [CyclicRegular](TodaFluctuation/CyclicRegular.lean) | `regular` (16), `channel_eigenvector` (34) |
| [CyclicSigns](TodaFluctuation/CyclicSigns.lean) | `sign_zero` (16), `bound_iff` (27), `grows` (38), `resonance` (49), `threshold_pair` (70) |
| [CyclicTranslation](TodaFluctuation/CyclicTranslation.lean) | `self_zero` (15), `translation` (18), `translation_l2` (53) |
| [CyclicShift](TodaFluctuation/CyclicShift.lean) | `nonzero_tail` (16), `no_exponential_sum` (40) |
| [CyclicBridge](TodaFluctuation/CyclicBridge.lean) | `scattering_solution` (51), `zero_solution` (76) |
| [CyclicEnergy](TodaFluctuation/CyclicEnergy.lean) | `energy_order` (17), `a4_collision` (36) |
| [CyclicTail](TodaFluctuation/CyclicTail.lean) | `no_correction` (44) |
| [CyclicIncident](TodaFluctuation/CyclicIncident.lean) | `scattering_op` (14), `field_op` (21), `scattering_limits` (26), `physical_limits` (65) |
| [CyclicClosed](TodaFluctuation/CyclicClosed.lean) | `closed_pair` (27) |
| [CyclicProduct](TodaFluctuation/CyclicProduct.lean) | `a4_product` (46) |
| [CyclicRates](TodaFluctuation/CyclicRates.lean) | `folded_rate` (13), `no_closed_correction` (31) |

## Toda.Folded

| Module | Public theorems |
|---|---|
| [FoldFactor](TodaFluctuation/FoldFactor.lean) | `product` (22), `last` (29), `factor_deriv` (34), `double_order` (41), `physical` (56), `half` (64), `angle_lt` (69), `bounds` (72), `threshold` (76), `below` (87) |
| [FoldProfile](TodaFluctuation/FoldProfile.lean) | `rescale` (23), `profile_at` (26), `profile_deriv` (31), `kappa_at` (44), `kappa_deriv` (48), `lambda_deriv` (60) |
| [FoldDecay](TodaFluctuation/FoldDecay.lean) | `R_ne` (20), `R_neg` (21), `rev_eq` (24), `rev_ne` (28), `head_rev` (32), `R_left` (37), `R_right` (42), `xR_right` (47), `xR_left` (53), `tau_left` (57), `rev_right` (61), `head_left` (65), `head_right` (68), `tangent_left` (73), `tangent_right` (80), `tau_cont` (92), `rev_cont` (96), `head_cont` (100), `tangent_cont` (103), `head_integrable` (125), `head_L2` (138) |
| [FoldThreshold](TodaFluctuation/FoldThreshold.lean) | `mass_pos` (15), `spectral_order` (26), `not_isolated` (63), `strict_thresholds` (68), `bottom` (73) |
| [FoldMode](TodaFluctuation/FoldMode.lean) | `D_ne` (41), `nat_ne` (49), `neg_last` (53), `channel_ne` (58), `modeTail_channel` (71), `modeTail_ne` (87), `modeHead_left` (95), `modeHead_right` (100), `modeTangent_left` (105), `modeTangent_right` (110), `nonzero_limit` (115), `modeTangent_not_L2` (131) |
| [FoldSlope](TodaFluctuation/FoldSlope.lean) | `R_deriv` (18), `head_slope` (22), `upper_slope` (35), `tangent_slope` (44), `slope_left` (74), `slope_right` (83) |
| [FoldBounds](TodaFluctuation/FoldBounds.lean) | `modeHead_L2` (30), `modeTangent_cont` (35), `modeTangent_bounded` (40) |
| [FoldChannel](TodaFluctuation/FoldChannel.lean) | `incident_at` (18), `incident_deriv` (22), `incident_scaled` (28), `transmitted_scaled` (41), `modeHead_ne` (55) |
| [FoldRegular](TodaFluctuation/FoldRegular.lean) | `eval_tau` (21), `exists_regular` (27), `C_neg` (53), `wave_neg` (57), `head_invariant` (60), `tangent_invariant` (65) |
| [FoldPotential](TodaFluctuation/FoldPotential.lean) | `potential` (73) |
| [FoldLeft](TodaFluctuation/FoldLeft.lean) | `tangent_half` (16), `modeTangent_left_L2` (35) |
| [FoldOrthogonal](TodaFluctuation/FoldOrthogonal.lean) | `boundary_deriv` (22), `boundary_limit` (43), `orthogonal` (72) |

## Toda.Pair

| Module | Public theorems |
|---|---|
| [Pair](TodaFluctuation/Pair.lean) | `regular` (18), `pair_coeff` (25), `expansion` (33) |
| [BridgePair](TodaFluctuation/BridgePair.lean) | `particle` (21), `positive` (25), `static_pair` (29), `factors` (36), `solution` (59) |
| [Special](TodaFluctuation/Special.lean) | `kappa_square` (12), `varied` (19) |
| [ClosedForm](TodaFluctuation/ClosedForm.lean) | `weighted` (20), `leading` (37), `column_solves` (55) |
| [Equations](TodaFluctuation/Equations.lean) | `equations` (16) |
| [ClosedWave](TodaFluctuation/ClosedWave.lean) | `closed_solution` (19) |
| [MassBound](TodaFluctuation/MassBound.lean) | `real_dispersion` (18), `estimate` (24) |
| [NoTail](TodaFluctuation/NoTail.lean) | `no_sum` (15) |
| [Obstruction](TodaFluctuation/Obstruction.lean) | `no_correction` (19), `twice_of_rhs` (42), `no_lift` (55) |
| [ThresholdBlock](TodaFluctuation/ThresholdBlock.lean) | `threshold_block` (17) |

## Toda.Obstruction

| Module | Public theorems |
|---|---|
| [Failure](TodaFluctuation/Failure.lean) | `cyclic` (13), `folded` (24) |

## Toda.Jost

| Module | Public theorems |
|---|---|
| [JostSpan](TodaFluctuation/JostSpan.lean) | `decays` (16), `solves_mirror` (50), `classical_wave` (59), `spans_left` (80), `spans` (102) |
| [JostBasis](TodaFluctuation/JostBasis.lean) | `conjugate_limit` (19), `conjugate_potential` (29), `coords_apply` (45), `coords_twice` (52), `coords_square` (68), `coords_injective` (75), `coords_op` (82), `coords_bound` (98) |
| [JostGerm](TodaFluctuation/JostGerm.lean) | `extend` (15), `product_germ` (34), `product_order` (39) |
| [JostDet](TodaFluctuation/JostDet.lean) | `wronskian_sum` (20), `skew` (35), `change` (39), `independent` (56), `free_nonzero` (70) |
| [JostTriangular](TodaFluctuation/JostTriangular.lean) | `negligible` (32), `triangular` (73), `det_triangular` (92) |
| [JostPoly](TodaFluctuation/JostPoly.lean) | `collect` (18), `constant` (28), `basic` (31), `add` (36), `mul` (42), `sub` (52), `term` (55), `derivative` (62), `rational` (72), `rat_mul` (76), `rat_add` (84), `rat_sub` (93), `rat_sum` (97), `rat_deriv` (104) |
| [JostTransfer](TodaFluctuation/JostTransfer.lean) | `exponential_bound` (16), `left_bound` (35) |
| [JostFree](TodaFluctuation/JostFree.lean) | `plane_deriv` (17), `plane_entry` (26), `plane_table` (33) |
| [JostFrame](TodaFluctuation/JostFrame.lean) | `incoming_mirror` (22), `mirror_heads` (28), `unmirror` (35), `incoming_frame` (43), `mirror_potential` (62), `same_det` (69), `dimension` (85) |
| [JostLeading](TodaFluctuation/JostLeading.lean) | `log_slope` (16), `vanishing_deriv` (55), `slope` (75) |
| [JostEntry](TodaFluctuation/JostEntry.lean) | `normalized_deriv` (19), `rational_deriv` (30), `slope_limit` (35), `rational_wronskian` (40), `clear` (54), `hirota` (69) |
| [JostFactor](TodaFluctuation/JostFactor.lean) | `entry` (32), `factor` (44), `ratio` (70), `jost_pais` (82) |
| [JostPolynomial](TodaFluctuation/JostPolynomial.lean) | `polynomial` (18), `of_polynomials` (28) |
| [JostContinuation](TodaFluctuation/JostContinuation.lean) | `wronskian_germ` (20), `entry_germ` (28), `determinant_germ` (48), `determinant_order` (57) |

## Toda.Multiplicity

| Module | Public theorems |
|---|---|
| [Multiplicity](TodaFluctuation/Multiplicity.lean) | `power` (17), `order` (22), `count` (33) |
| [Combine](TodaFluctuation/Combine.lean) | `spectral_count` (14) |
