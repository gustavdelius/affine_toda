# Theorem index for milestone 8

The 204 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](CONTINUUM_GUIDE.md) for hypotheses and the [audit](audit-continuum.txt) for dependencies.

```lean
import TodaContinuum

#check Toda.Modal.physical
#check Toda.Modal.complete
#check Toda.Modal.negative
#check Toda.Modal.translation
#check Toda.CyclicLimit.convergence
#check Toda.CyclicLimit.trace_limit
#check Toda.CyclicLimit.invertible
#check Toda.Green.compact_frame
```

## Toda.CyclicLimit (10)

| Module | Theorems |
|---|---|
| [Matrix](TodaContinuum/Matrix.lean) | `factors` (25), `first_cont` (49), `bounded` (58) |
| [Limit](TodaContinuum/Limit.lean) | `sheet_open` (20), `finite` (40), `convergence` (45), `exists_mesh` (67) |
| [Trace](TodaContinuum/Trace.lean) | `trace_limit` (14) |
| [Operator](TodaContinuum/Operator.lean) | `good` (15), `invertible` (46) |

## Toda.Fredholm (14)

| Module | Theorems |
|---|---|
| [Integral](TodaContinuum/Integral.lean) | `cell_nn` (19), `mass` (22), `tuple` (28), `tuple_ae` (42) |
| [Series](TodaContinuum/Series.lean) | `continuous_integrand` (29), `discrete` (36), `order_limit` (43) |
| [Converge](TodaContinuum/Converge.lean) | `estimates` (16) |
| [IntegralGreen](TodaContinuum/IntegralGreen.lean) | `green_cont` (20), `green_sample` (26), `green_limit` (38), `mesh_exists` (51) |
| [IntegralPais](TodaContinuum/IntegralPais.lean) | `quadrature` (19), `jost_pais` (25) |

## Toda.Green (54)

| Module | Theorems |
|---|---|
| [GreenGrid](TodaContinuum/GreenGrid.lean) | `weight_nn` (32), `quad` (35), `mass` (42), `support` (47) |
| [GreenDini](TodaContinuum/GreenDini.lean) | `damp` (16) |
| [GreenQuad](TodaContinuum/GreenQuad.lean) | `converge` (17), `uniform` (31) |
| [GreenVolterra](TodaContinuum/GreenVolterra.lean) | `lower_cont` (26) |
| [GreenSmall](TodaContinuum/GreenSmall.lean) | `small_solve` (18) |
| [GreenBounds](TodaContinuum/GreenBounds.lean) | `bounds` (22), `read_sum` (50), `budget_bound` (55) |
| [GreenFTC](TodaContinuum/GreenFTC.lean) | `box_support` (19), `front_eq` (22), `front_deriv` (33), `back_deriv` (47), `front_free` (61), `back_free` (67) |
| [GreenMoments](TodaContinuum/GreenMoments.lean) | `piece` (16), `left_moment` (42), `right_moment` (51) |
| [GreenResidual](TodaContinuum/GreenResidual.lean) | `residuals` (20) |
| [GreenExist](TodaContinuum/GreenExist.lean) | `solve_tri` (19), `triangle` (48), `columns` (56) |
| [GreenScale](TodaContinuum/GreenScale.lean) | `lower_eq` (18), `out_eq` (25), `flip_mem` (32), `left_sum` (41), `right_sum` (54) |
| [GreenBeam](TodaContinuum/GreenBeam.lean) | `plane` (13), `beam_d` (17) |
| [GreenUnique](TodaContinuum/GreenUnique.lean) | `homogeneous` (17), `unique_tri` (50), `unique_columns` (71) |
| [GreenTrial](TodaContinuum/GreenTrial.lean) | Trial matrices and residual bounds |
| [GreenBeamODE](TodaContinuum/GreenBeamODE.lean) | `west_ode` (12), `east_ode` (30), `cut` (49) |
| [GreenRead](TodaContinuum/GreenRead.lean) | `front_int` (20), `back_int` (24), `west_read` (34), `east_read` (49) |
| [GreenFinish](TodaContinuum/GreenFinish.lean) | `left_eval` (19), `right_eval` (29), `approximates` (38) |
| [GreenColumns](TodaContinuum/GreenColumns.lean) | `wl_sum` (17), `er_sum` (29), `west_col` (40), `east_col` (57) |
| [GreenFrame](TodaContinuum/GreenFrame.lean) | `west_head` (20), `east_head` (30), `action_eq` (41), `frame` (45) |
| [GreenResult](TodaContinuum/GreenResult.lean) | `compact_frame` (16) |

## Toda.Minor (47)

| Module | Theorems |
|---|---|
| [MinorTuple](TodaContinuum/MinorTuple.lean) | `fiber` (14), `tuples` (50), `weighted_sum` (73) |
| [MinorKernel](TodaContinuum/MinorKernel.lean) | `entries` (18), `nonzero` (25), `kernel_diff` (28), `kernel_cont` (37) |
| [MinorAction](TodaContinuum/MinorAction.lean) | `row` (25), `acts` (31), `fubini` (39) |
| [MinorBorder](TodaContinuum/MinorBorder.lean) | `update` (22), `quotient` (29), `sites` (38), `finite_eq` (51) |
| [MinorBound](TodaContinuum/MinorBound.lean) | `mass` (15), `bound` (19) |
| [MinorOperator](TodaContinuum/MinorOperator.lean) | `area` (19), `output` (36), `square` (45), `representation` (88) |
| [MinorUniform](TodaContinuum/MinorUniform.lean) | `pointwise` (18), `locally` (22), `series` (37) |
| [MinorKernelBound](TodaContinuum/MinorKernelBound.lean) | `kernel_bound` (16), `mesh_eq` (49) |
| [MinorMoving](TodaContinuum/MinorMoving.lean) | `moving` (18), `fixed_order` (36) |
| [MinorLimit](TodaContinuum/MinorLimit.lean) | `joint_det` (16), `locally_uniform` (38) |
| [MinorAnalytic](TodaContinuum/MinorAnalytic.lean) | `differentiable` (18), `analytic` (35), `trace_limit` (51) |
| [MinorRatio](TodaContinuum/MinorRatio.lean) | `det_bound` (16), `border_bound` (29), `ratio_bound` (38) |
| [MinorBirman](TodaContinuum/MinorBirman.lean) | `birman` (17) |
| [MinorRatioLimit](TodaContinuum/MinorRatioLimit.lean) | `ratio_limit` (20) |
| [MinorContinuous](TodaContinuum/MinorContinuous.lean) | `joint_continuous` (13), `regular` (29) |
| [MinorEquation](TodaContinuum/MinorEquation.lean) | `integral_mesh` (18), `equation` (24) |
| [MinorTranspose](TodaContinuum/MinorTranspose.lean) | `transpose_det` (15), `transpose_resolvent` (23), `right_equation` (36) |
| [MinorInverse](TodaContinuum/MinorInverse.lean) | `compose` (17), `inverse` (37), `unit` (55) |

## Toda.Modal (28)

| Module | Theorems |
|---|---|
| [Transform](TodaContinuum/Transform.lean) | `decay` (19), `potential` (27), `derivatives` (32), `regular` (37), `left` (50) |
| [TransformBound](TodaContinuum/TransformBound.lean) | `inject` (13), `equation` (20), `bound` (33) |
| [TransformTail](TodaContinuum/TransformTail.lean) | `entry_bound` (14), `exponential` (22) |
| [Fourier](TodaContinuum/Fourier.lean) | `nonsingular` (21), `sign` (29), `dispersion` (40), `diagonalize` (52), `count` (63), `incoming` (73) |
| [Mode](TodaContinuum/Mode.lean) | `eigen` (25), `reference_eq` (36), `count_lifted` (47), `left_lifted` (53) |
| [Channel](TodaContinuum/Channel.lean) | `simple` (21), `keep` (25), `shift_channel` (34), `channels` (43) |
| [Jordan](TodaContinuum/Jordan.lean) | `physical` (35), `complete` (56) |
| [Energy](TodaContinuum/Energy.lean) | `negative` (19), `translation` (32) |

## Toda.Physical (51)

| Module | Theorems |
|---|---|
| [PhysicalEnergy](TodaContinuum/PhysicalEnergy.lean) | `clear_nonpos` (14), `rate_energy` (24), `order_neg` (31), `order_zero` (41) |
| [PhysicalMesh](TodaContinuum/PhysicalMesh.lean) | `quantize` (15), `quantize_all` (41) |
| [PhysicalRate](TodaContinuum/PhysicalRate.lean) | `rate_pos` (12), `rate_diff` (20) |
| [PhysicalPlane](TodaContinuum/PhysicalPlane.lean) | `root_sum` (13), `row_sum` (16), `col_sum` (22), `reconstruct_sum` (27) |
| [PhysicalWeight](TodaContinuum/PhysicalWeight.lean) | `eigen` (16), `free_entry` (20), `weight_formula` (30), `inv_left` (46), `inv_scaled` (50), `inv_right` (55) |
| [PhysicalScalar](TodaContinuum/PhysicalScalar.lean) | `nonpositive` (15), `first_order` (26), `free_scalar` (38) |
| [Physical](TodaContinuum/Physical.lean) | `left_factor` (16), `right_factor` (25), `coeff_limit` (36), `tends` (43), `potential` (66), `exponential` (77) |
| [PhysicalDecay](TodaContinuum/PhysicalDecay.lean) | `weighted_bound` (19), `full_bound` (36), `exp_envelope` (49), `moment` (60) |
| [PhysicalRoots](TodaContinuum/PhysicalRoots.lean) | `total_equation` (18), `physical_step` (29), `classical_sum_zero` (46), `root_total` (59), `root_sum_zero` (69) |
| [PhysicalFactors](TodaContinuum/PhysicalFactors.lean) | `density_pos` (20), `measurable_density` (22), `finite` (25), `equivalent` (28), `integral` (33), `factor` (42), `continuous_U` (46), `bounded_U` (51), `integral_factor` (59) |
| [PhysicalShift](TodaContinuum/PhysicalShift.lean) | `shift_potential` (14), `shift_graph` (20), `shift_inclusion` (30), `shift_roots` (41) |
| [PhysicalSimple](TodaContinuum/PhysicalSimple.lean) | `simple` (14), `shift_simple` (38) |
