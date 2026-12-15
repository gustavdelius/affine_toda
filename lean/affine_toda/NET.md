# Theorem index for milestone 9

The 109 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](NET_GUIDE.md) for hypotheses and the [audit](audit-net.txt) for dependencies.

```lean
import TodaNet

#check Toda.Net.isolated_net_count
#check Toda.Net.net_count
#check Toda.Net.basis
#check Toda.Net.classification
#check Toda.Net.product_test
#check Toda.Net.occurs
#check Toda.Net.ray
#check Toda.Net.off_ray
#check Toda.Net.a4_cancel
#check Toda.Net.a4_below
```

## Toda.Collision (10)

| Module | Theorems |
|---|---|
| [CollisionCancel](TodaNet/CollisionCancel.lean) | `reciprocal_info` (23), `match_exp` (41), `cancel` (50) |
| [Formula](TodaNet/Formula.lean) | Explicit regularized pole column |
| [CollisionSolve](TodaNet/CollisionSolve.lean) | `right_sol` (17), `diff_sol` (31), `expr` (42), `tangent_sol` (59) |
| [CollisionWave](TodaNet/CollisionWave.lean) | `derivative` (19), `normalized` (39), `solution` (53) |

## Toda.Net (37)

| Module | Theorems |
|---|---|
| [Direct](TodaNet/Direct.lean) | `left_square` (19), `lift_op` (40), `direct` (45) |
| [Spectrum](TodaNet/Spectrum.lean) | `resolvent_bound` (28), `cut_limit` (40) |
| [Bound](TodaNet/Bound.lean) | `retained` (19) |
| [Limits](TodaNet/Limits.lean) | `left_W` (22), `west` (33), `east` (50) |
| [Modes](TodaNet/Modes.lean) | `eigen` (28), `reference_eq` (40), `dimension` (51) |
| [Scatter](TodaNet/Scatter.lean) | `plain` (18), `ordinary` (44), `slow` (51) |
| [Fast](TodaNet/Fast.lean) | `sum_W` (18), `fast` (24) |
| [Sew](TodaNet/Sew.lean) | `genuine` (23), `put` (33) |
| [Ray](TodaNet/Ray.lean) | `continuum` (19), `ray` (31), `off_ray` (38) |
| [Basis](TodaNet/Basis.lean) | `basis` (27) |
| [Count](TodaNet/Count.lean) | `on_plane` (31), `classification` (39), `net_count` (56) |
| [Isolated](TodaNet/Isolated.lean) | `spectral` (23), `isolated_net_count` (31) |
| [Support](TodaNet/Support.lean) | `occurs` (23), `product_test` (47), `discrete` (55), `no_nonreal` (61), `a4_cancel` (66) |
| [Example](TodaNet/Example.lean) | `zero_mode` (24), `third` (37), `fourth` (57), `a4_below` (67) |

## Toda.Packet (15)

| Module | Theorems |
|---|---|
| [PacketStep](TodaNet/PacketStep.lean) | `phase_norm` (22), `step_smooth` (26), `phase_sol` (30), `residual_compact` (36), `residual_mem` (53) |
| [PacketWindow](TodaNet/PacketWindow.lean) | `window_smooth` (16), `window_diff` (20), `commutes` (29), `window_value` (37), `window_norm` (46), `plateau` (52), `window_compact` (58) |
| [PacketNorm](TodaNet/PacketNorm.lean) | `translate` (14), `lower` (26) |
| [PacketResult](TodaNet/PacketResult.lean) | `packets` (13) |

## Toda.PairNet (25)

| Module | Theorems |
|---|---|
| [PairBase](TodaNet/PairBase.lean) | `swap_fixed` (36), `disjoint` (40), `positive` (45) |
| [PairSwap](TodaNet/PairSwap.lean) | `energy_of_rate` (14), `rate_of_energy` (19), `swap_pole` (24), `swap_lost` (42), `involution` (57), `swap_injective` (70), `kept_sign` (73) |
| [PairOrder](TodaNet/PairOrder.lean) | `analytic` (13), `meromorphic` (18), `x_eq` (24), `zero_order` (30), `pole_order` (39), `regular_order` (49) |
| [PairSupport](TodaNet/PairSupport.lean) | `isolated` (15), `survives` (27) |
| [PairCount](TodaNet/PairCount.lean) | `signed` (18), `sum_order` (39), `product_order` (55) |
| [PairExample](TodaNet/PairExample.lean) | `nonreal_sheet` (15), `nonreal_zero` (22), `a4_sheet` (30), `a4_zero` (37) |

## Toda.SimpleNet (20)

| Module | Theorems |
|---|---|
| [EdgeCriterion](TodaNet/EdgeCriterion.lean) | `criterion` (17) |
| [Seed](TodaNet/Seed.lean) | Head and obstruction data for one incoming channel |
| [EdgeLift](TodaNet/EdgeLift.lean) | `exhaust` (12) |
| [EdgeWeak](TodaNet/EdgeWeak.lean) | `weak_span` (14) |
| [EdgePulse](TodaNet/EdgePulse.lean) | `wave_norm` (17), `scatter_eq` (26), `scatter_sum` (31), `pulse_diff` (38), `pulse_op` (56) |
| [EdgeSheet](TodaNet/EdgeSheet.lean) | `two_le` (14), `min_le` (17), `threshold_le` (39), `slit_iff` (45), `sheet_iff` (50), `real_mem_iff` (60), `sheet_eq` (64) |
| [EdgeGrowth](TodaNet/EdgeGrowth.lean) | `separates` (16), `active` (38), `unique` (42) |
| [EdgePacket](TodaNet/EdgePacket.lean) | `packet` (14) |
| [EdgeClass](TodaNet/EdgeClass.lean) | `class_basis` (18) |

## Toda.TestNet (2)

| Module | Theorems |
|---|---|
| [PairResidual](TodaNet/PairResidual.lean) | `envelope` (14), `residual` (24) |
