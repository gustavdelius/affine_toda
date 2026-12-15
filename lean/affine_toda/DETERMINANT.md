# Theorem index for milestone 10

The 144 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](DETERMINANT_GUIDE.md) for hypotheses and the [audit](audit-det.txt) for dependencies.

```lean
import TodaDet

#check Toda.Det.fredholm
#check Toda.Det.continued
#check Toda.Det.series
#check Toda.Det.basis_limit
#check Toda.Det.nuclear
#check Toda.Det.identity
#check Toda.Det.cleared
#check Toda.Det.order
#check Toda.Det.vanish
#check Toda.Det.a4
#check Toda.Det.sector
#check Toda.Det.NuclearLimit.unique
```

## Toda.DeepDet (1)

| Module | Theorems |
|---|---|
| [OdeDeep](TodaDet/OdeDeep.lean) | `deep` (14) |

## Toda.Det (67)

| Module | Theorems |
|---|---|
| [Bounds](TodaDet/Bounds.lean) | `BC.mul` (24), `BC.const` (31), `BC.comp` (34), `BC.uniform` (38), `BC.sum` (44), `BC.integrable` (50), `BC.good` (55) |
| [Scale](TodaDet/Scale.lean) | `cancel` (25), `front_bound` (30), `back_bound` (37), `strict` (44), `tri_bound` (47) |
| [Weight](TodaDet/Weight.lean) | `aux_finite` (21), `densities` (26), `weights` (34), `transfer` (48) |
| [Kernel](TodaDet/Kernel.lean) | `triangular` (28), `kernel_eq` (32), `U₁` (42), `U₂` (47), `Q_bound` (57), `L_bound` (63) |
| [Inputs](TodaDet/Inputs.lean) | `Inputs.mass` (30), `Inputs.gap` (32), `Inputs.cont` (37), `Inputs.scaled` (41), `Inputs.column` (55) |
| [Moments](TodaDet/Moments.lean) | `Inputs.integral` (19), `Inputs.force` (37), `Inputs.moment` (42), `Inputs.lower` (51) |
| [Columns](TodaDet/Columns.lean) | `Inputs.equations` (20), `Inputs.volterra` (34) |
| [Nuclear](TodaDet/Nuclear.lean) | `norm_sum` (24), `by_features` (39) |
| [Factor](TodaDet/Factor.lean) | `Inputs.channels` (20), `Inputs.factor` (32) |
| [Normalize](TodaDet/Normalize.lean) | `direction_bound` (17), `restore` (23), `row` (29), `col` (34), `gram` (38) |
| [Identity](TodaDet/Identity.lean) | `deep` (19), `cleared` (25), `identity` (30), `germ` (35), `value` (39), `order` (45), `vanish` (49), `invertible` (53), `a4` (59) |
| [Compression](TodaDet/Compression.lean) | `entry` (18), `small` (27), `compression` (33) |
| [Operator](TodaDet/Operator.lean) | `nuclear` (18), `operator_identity` (27), `operator_product` (35) |
| [Canonical](TodaDet/Canonical.lean) | `NuclearLimit.sections` (20) |
| [Intrinsic](TodaDet/Intrinsic.lean) | `basis_countable` (21), `NuclearLimit.det` (30), `NuclearLimit.unique` (35), `NuclearLimit.basis` (38) |
| [Result](TodaDet/Result.lean) | `series` (17), `basis_limit` (24), `fredholm` (34), `continued` (41), `sector` (48) |

## Toda.ExtendDet (9)

| Module | Theorems |
|---|---|
| [ProfileContinueBase](TodaDet/ProfileContinueBase.lean) | `connected` (17), `off` (37), `analytic` (49), `cancel` (55) |
| [ProfileContinue](TodaDet/ProfileContinue.lean) | `cleared` (19), `identity` (42), `germ` (47) |
| [ProfileContinueOrder](TodaDet/ProfileContinueOrder.lean) | `order` (20), `vanish` (31) |

## Toda.Feature (13)

| Module | Theorems |
|---|---|
| [OdeProjection](TodaDet/OdeProjection.lean) | `proj_eq` (17), `proj_norm` (21), `proj_limit` (28) |
| [OdeFeatureBase](TodaDet/OdeFeatureBase.lean) | `mem` (20), `pair` (36), `pairing` (51) |
| [OdeFeature](TodaDet/OdeFeature.lean) | `norm_squared` (15), `norm_eq` (21), `continuous_vec` (25), `green` (35) |
| [OdeFeatureSpace](TodaDet/OdeFeatureSpace.lean) | `bundle_cont` (22), `bundle_bound` (30) |
| [OdeFeatureRealize](TodaDet/OdeFeatureRealize.lean) | `realize` (15) |

## Toda.NuclearDet (8)

| Module | Theorems |
|---|---|
| [ProfileAtomic](TodaDet/ProfileAtomic.lean) | `atomic` (14) |
| [ProfileNuclearBounds](TodaDet/ProfileNuclearBounds.lean) | `partialBound` (15), `productBound` (20), `square` (27), `lift` (39) |
| [ProfileNuclearAction](TodaDet/ProfileNuclearAction.lean) | `pair` (19), `act` (27) |
| [ProfileNuclear](TodaDet/ProfileNuclear.lean) | `expansion` (16) |

## Toda.OdeDet (14)

| Module | Theorems |
|---|---|
| [OdeLimits](TodaDet/OdeLimits.lean) | `projection` (18), `derivative_zero` (42) |
| [OdeMoment](TodaDet/OdeMoment.lean) | `scale_deriv` (18), `moment_deriv` (24), `moment_lim` (32) |
| [OdeTail](TodaDet/OdeTail.lean) | `flip` (15), `reverse_int` (21), `reverse_lim` (34), `reverse_eval` (49) |
| [OdeGreen](TodaDet/OdeGreen.lean) | `lower_eval` (16), `lower_int` (25), `volterra` (37) |
| [OdeFormula](TodaDet/OdeFormula.lean) | `transmission` (14), `formula` (30) |

## Toda.ProfileDet (11)

| Module | Theorems |
|---|---|
| [Data](TodaDet/Data.lean) | Definitions |
| [ProfileMatrix](TodaDet/ProfileMatrix.lean) | `no_constant` (17), `nonconstant` (24), `force` (34), `component` (45) |
| [ProfileTails](TodaDet/ProfileTails.lean) | `shift_left` (18), `shift_right` (31), `tails` (44) |
| [ProfileOde](TodaDet/ProfileOde.lean) | `ode` (16) |
| [ProfileLimits](TodaDet/ProfileLimits.lean) | `normalize` (19), `projected` (40), `limits` (67) |

## Toda.SplitDet (21)

| Module | Theorems |
|---|---|
| [SplitBasisIndex](TodaDet/SplitBasisIndex.lean) | `coordinates` (14) |
| [SplitConverge](TodaDet/SplitConverge.lean) | `order_limit` (17), `varying` (41) |
| [SplitDensity](TodaDet/SplitDensity.lean) | `tuple_density` (17), `product_density` (39) |
| [SplitFeature](TodaDet/SplitFeature.lean) | `term_bound` (17), `det_limit` (31) |
| [SplitFinite](TodaDet/SplitFinite.lean) | `triangular` (27), `finite_split` (38) |
| [SplitGauge](TodaDet/SplitGauge.lean) | `row_column` (14), `gauge` (30) |
| [SplitQuadrature](TodaDet/SplitQuadrature.lean) | `conv_bound` (17), `modified_bound` (27), `conv_limit` (43) |
| [SplitLimit](TodaDet/SplitLimit.lean) | `kernel_limit` (19), `channel_limit` (43) |
| [SplitResult](TodaDet/SplitResult.lean) | `split_det` (14) |
| [SplitFeatureResult](TodaDet/SplitFeatureResult.lean) | `feature_finite` (20), `feature_limit` (38) |
| [SplitBasis](TodaDet/SplitBasis.lean) | `basis` (20) |
| [SplitSection](TodaDet/SplitSection.lean) | `sections` (15) |
