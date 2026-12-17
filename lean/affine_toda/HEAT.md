# Theorem index for milestone 12

The 215 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](HEAT_GUIDE.md) for hypotheses and the [audit](audit-heat.txt) for dependencies.

```lean
import TodaHeat

#check Toda.Heat.resolvents
#check Toda.Heat.diagonal
#check Toda.Heat.resolvent_trace
#check Toda.Heat.inverse
#check Toda.Heat.formula
#check Toda.Phase.normalized_real_order
#check Toda.Phase.normalized_widths
#check Toda.Heat.spectral_heat
#check Toda.Heat.cyclic
#check Toda.Heat.continuum
#check Toda.Heat.error_function
#check Toda.Heat.positive
#check Toda.Heat.limit
#check Toda.Gauss.kink
#check Toda.Gauss.a3
```

## Toda.Gauss (37)

| Module | Theorems |
|---|---|
| [GaussBase](TodaHeat/GaussBase.lean) | `erf_zero` (17), `erf_neg` (19), `erfc` (24), `erf_bound` (37), `erf_deriv` (45), `erf_cont` (50), `term_cont` (53), `term_neg` (57), `term_zero` (60) |
| [GaussFourierBase](TodaHeat/GaussFourierBase.lean) | `power_step` (16), `second_moment` (40) |
| [GaussGreenBase](TodaHeat/GaussGreenBase.lean) | `green_symm` (14), `green_mem` (17), `green_integrable` (22), `left_tail` (27), `right_tail` (42), `between` (59) |
| [GaussExamples](TodaHeat/GaussExamples.lean) | `kink` (17), `kink_unit` (25), `a3` (31) |
| [GaussMoment](TodaHeat/GaussMoment.lean) | `diff` (14), `moment_integral` (25) |
| [GaussFourier](TodaHeat/GaussFourier.lean) | `cubic` (15) |
| [GaussGreen](TodaHeat/GaussGreen.lean) | `ordered` (14), `convolution` (25), `column_ae` (38), `column_action` (43), `pairing` (51), `column_sq` (59), `column_cont` (64), `column_bound` (74) |
| [Gauss](TodaHeat/Gauss.lean) | `weighted` (12), `laplace` (25) |
| [GaussBochner](TodaHeat/GaussBochner.lean) | `synth_integrable` (16), `green_bound` (22), `synth_prod` (28), `synthesize` (41) |

## Toda.Heat (122)

| Module | Theorems |
|---|---|
| [Levels](TodaHeat/Levels.lean) | `bound` (28), `product` (34), `negative` (48), `root_pos` (56), `root_sq` (59), `at_negative` (63), `safe` (73) |
| [PhaseGrowth](TodaHeat/PhaseGrowth.lean) | `growth` (16) |
| [Jacobi](TodaHeat/Jacobi.lean) | `family_deriv` (16), `inverse_entry` (25), `sample_trace` (35) |
| [LaplaceTraceBase](TodaHeat/LaplaceTraceBase.lean) | `RankFamily.integrable` (34), `RankFamily.nuclear` (45), `RankFamily.diagonal` (49), `RankFamily.limit` (56) |
| [LaplaceGeneratorBase](TodaHeat/LaplaceGeneratorBase.lean) | `translate_tail` (18), `vector_integral` (36), `lap_commute` (42), `lap_shift` (55) |
| [Derivative](TodaHeat/Derivative.lean) | `well_derivative` (17), `factor` (40), `transform` (53), `nonzero` (63) |
| [LaplaceAsymptotic](TodaHeat/LaplaceAsymptotic.lean) | `erf_limit` (19), `term_decay` (30), `energy_pos` (38), `large_time` (51) |
| [LaplacePositive](TodaHeat/LaplacePositive.lean) | `erf_mono` (19), `term_mono` (25), `strictly_positive` (49) |
| [GaussVerticalBase](TodaHeat/GaussVerticalBase.lean) | `kernel_mass` (14), `vertical_rate` (39) |
| [JacobiLimit](TodaHeat/JacobiLimit.lean) | `jacobi` (18) |
| [LaplaceFourier](TodaHeat/LaplaceFourier.lean) | `continuous_transform` (14), `dominated_transform` (17), `fourier_functional` (41), `fourier_trace` (48) |
| [LaplaceTrace](TodaHeat/LaplaceTrace.lean) | `RankFamily.product` (17), `nuclear_integrals` (30), `trace_limit` (46) |
| [LaplaceTracePlane](TodaHeat/LaplaceTracePlane.lean) | `reassemble` (31), `clip_apply` (44), `cutoff_apply` (51), `cutoff_bound` (58), `probe_rank` (69) |
| [PhaseClass](TodaHeat/PhaseClass.lean) | `test_of_unbounded` (20), `class_of_limit` (43) |
| [LaplaceGenerator](TodaHeat/LaplaceGenerator.lean) | `generator` (16), `generator_iff` (36) |
| [Waves](TodaHeat/Waves.lean) | `mode` (35), `incoming_apply` (55), `project_out` (61), `dg` (67), `derivative_kernel` (81) |
| [PhaseControl](TodaHeat/PhaseControl.lean) | `Controlled.sub` (19), `RankFamily.compose` (33), `RankFamily.controlled` (45), `controlled` (78) |
| [LaplaceTraceFinite](TodaHeat/LaplaceTraceFinite.lean) | `cutoff_idempotent` (13), `cutoff_finite` (22), `finite_sections` (36) |
| [LaplaceTracePhysical](TodaHeat/LaplaceTracePhysical.lean) | `plane_trace_limit` (19) |
| [PhaseWaves](TodaHeat/PhaseWaves.lean) | `waves` (15), `paired` (49) |
| [Synthesis](TodaHeat/Synthesis.lean) | `analysis_map` (33), `source_int` (52), `component_map` (60), `synthesis_map` (74) |
| [PhaseCubic](TodaHeat/PhaseCubic.lean) | `cubic_expand` (16), `product_norm` (22), `shifted_norm` (26), `cubic_bound` (34), `Controlled.cubic` (51) |
| [Formula](TodaHeat/Formula.lean) | `continuous_heat` (21), `laplace_heat` (32), `inverse` (48), `formula` (53) |
| [LaplaceShift](TodaHeat/LaplaceShift.lean) | `shifted_integral` (17), `shifted_bound` (35) |
| [Correction](TodaHeat/Correction.lean) | `correction` (35) |
| [LaplaceBridge](TodaHeat/LaplaceBridge.lean) | `hasTransform_of_observations` (14), `hasTransform_of_trace` (42) |
| [Resolvent](TodaHeat/Resolvent.lean) | `Resolves.unique` (32), `resolvents` (49), `diagonal` (89), `relative` (105) |
| [Exponential](TodaHeat/Exponential.lean) | `line_re` (24), `real_inverse` (26), `vertical_integrable` (34), `damped_int` (47), `square_int` (51), `square_sub` (66), `frequency` (72) |
| [LaplaceComparison](TodaHeat/LaplaceComparison.lean) | `compare_observations` (14) |
| [LaplaceVector](TodaHeat/LaplaceVector.lean) | `Observes.entry` (21), `Observes.sum` (27), `probe_observes` (38), `plane_observes` (43), `hasTransform_of_plane` (47) |
| [GaussVertical](TodaHeat/GaussVertical.lean) | `free_vertical` (14) |
| [PhaseVertical](TodaHeat/PhaseVertical.lean) | `absorb` (15), `vertical` (26) |
| [Transport](TodaHeat/Transport.lean) | `Resolves.change` (25), `Resolves.right` (34), `transport` (45), `control` (61) |
| [Evolution](TodaHeat/Evolution.lean) | `Evolution.data` (37), `Evolution.real` (50), `real_trace` (62) |
| [LaplaceIdentify](TodaHeat/LaplaceIdentify.lean) | `identify_trace` (17) |
| [HeatTrace](TodaHeat/HeatTrace.lean) | `line_norm` (33), `pair_limit` (40), `heat_trace` (68), `spectral_trace` (92) |
| [Result](TodaHeat/Result.lean) | `HasTrace.unique` (35), `spectral_heat` (38), `positive` (42), `limit` (47), `resolvent_trace` (55), `cyclic` (67), `continuum` (71), `error_function` (75) |

## Toda.Laplace (5)

| Module | Theorems |
|---|---|
| [LaplaceMoment](TodaHeat/LaplaceMoment.lean) | `Moments.poly` (25), `Moments.test` (36) |
| [LaplaceLocal](TodaHeat/LaplaceLocal.lean) | `Moments.zero` (11) |
| [Laplace](TodaHeat/Laplace.lean) | `shifted` (13), `unique` (30) |

## Toda.Phase (51)

| Module | Theorems |
|---|---|
| [PhaseBase](TodaHeat/PhaseBase.lean) | `gaussian` (23), `time_integral` (34), `integrable_joint` (43), `marginal` (60) |
| [PhaseRoot](TodaHeat/PhaseRoot.lean) | `point_injective` (19), `line_analytic` (22), `line_order` (25), `quotient_order` (42), `jump_neg` (48), `jump_at` (53) |
| [Phase](TodaHeat/Phase.lean) | `density_eq` (13), `integral_weight` (22), `evaluate` (29) |
| [PhaseCollect](TodaHeat/PhaseCollect.lean) | `jump_off` (15), `jump_weight` (24), `collect` (36) |
| [PhaseSigned](TodaHeat/PhaseSigned.lean) | `density_neg` (16), `atom_neg` (20), `signed` (23) |
| [PhaseLog](TodaHeat/PhaseLog.lean) | `log_well` (19), `log_density` (40) |
| [PhaseProduct](TodaHeat/PhaseProduct.lean) | `regular` (18), `continuum_eq` (31), `product` (39) |
| [PhaseLevel](TodaHeat/PhaseLevel.lean) | `levelC_eq` (28), `level_eq` (45), `level_formula` (49), `levels_formula` (57) |
| [PhaseOrder](TodaHeat/PhaseOrder.lean) | `order_eq` (21), `order_neg` (39), `threshold` (43), `level_meromorphic` (49), `threshold_analytic` (54), `support` (60), `normalized_support` (74) |
| [PhaseRoots](TodaHeat/PhaseRoots.lean) | `mem_roots` (19), `lower_iff` (28), `root_bound` (41), `roots_weight` (47) |
| [PhaseTrace](TodaHeat/PhaseTrace.lean) | `discrete_eq` (23), `spectral_eq` (29), `mem_widths` (39), `widths_eq` (52), `spectral_erf` (68) |
| [PhaseNormalized](TodaHeat/PhaseNormalized.lean) | `point_ne` (15), `normalized_order` (18), `normalized_real_order` (26), `normalized_neg` (30), `normalized_zero` (34), `normalized_real` (38), `normalized_widths` (45) |
