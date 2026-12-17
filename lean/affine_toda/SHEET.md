# Theorem index for milestone 11

The 101 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](SHEET_GUIDE.md) for hypotheses and the [audit](audit-sheet.txt) for dependencies.

```lean
import TodaSheet

#check Toda.Sheet.classification
#check Toda.Sheet.union
#check Toda.Sheet.nonnegative
#check Toda.Sheet.isolated_levels
#check Toda.Sheet.zero
#check Toda.Sheet.a4_spectrum
#check Toda.Sheet.sector
#check Toda.Sheet.realize
#check Toda.Sheet.birman
#check Toda.Sheet.inverse
#check Toda.Sheet.resolvent
#check Toda.Sheet.physical_resolvent
#check Toda.Sheet.contour_rank
```

## Toda.FreeMode (23)

| Module | Theorems |
|---|---|
| [ModeDiff](TodaSheet/ModeDiff.lean) | `weak_sub` (15), `h2_sub` (28), `diff` (34), `delta_col` (45), `delta_plane` (52) |
| [ModeProjection](TodaSheet/ModeProjection.lean) | `project_apply` (29), `combine_ae` (32), `project_ae` (39), `formula` (57), `physical` (60) |
| [ModeWeak](TodaSheet/ModeWeak.lean) | `test` (15), `weak` (23), `h2` (32) |
| [ModeUnique](TodaSheet/ModeUnique.lean) | `constant_potential` (16), `diagonal_zero` (20), `free_unique` (37) |
| [ModeRecover](TodaSheet/ModeRecover.lean) | `recover` (17), `recover_ae` (38) |
| [ModeShift](TodaSheet/ModeShift.lean) | `shift` (13), `local_free` (30) |
| [ModeSolve](TodaSheet/ModeSolve.lean) | `diagonal` (18), `equation` (27), `solve` (40) |

## Toda.Kernel11 (10)

| Module | Theorems |
|---|---|
| [Weak](TodaSheet/Weak.lean) | `linear` (13), `product` (32), `exp_primitive` (55) |
| [Halves](TodaSheet/Halves.lean) | `reflected` (16), `weak_left` (20), `weak_right` (45) |
| [Green](TodaSheet/Green.lean) | `regular` (20), `sum_kernel` (47), `represents` (56), `solve` (67) |

## Toda.Schur (16)

| Module | Theorems |
|---|---|
| [SchurCompact](TodaSheet/SchurCompact.lean) | `compact` (14), `diff_of_inclusion` (23), `restrict_meromorphic` (37) |
| [SchurBounds](TodaSheet/SchurBounds.lean) | `row` (28), `moment_int` (31), `weighted` (42) |
| [SchurOperator](TodaSheet/SchurOperator.lean) | `major` (14), `square` (20), `estimate` (27), `solve` (66) |
| [Schur](TodaSheet/Schur.lean) | `reflect` (16), `marginal` (19), `flip` (35), `mass` (39), `forward` (52), `backward` (56) |

## Toda.Sheet (30)

| Module | Theorems |
|---|---|
| [Inverse](TodaSheet/Inverse.lean) | `Free.graph` (30), `Free.eigen` (35), `Free.konno` (54), `Free.unit` (67) |
| [Rows](TodaSheet/Rows.lean) | `projected` (25), `integrable` (42), `integrate` (61) |
| [Kernel](TodaSheet/Kernel.lean) | `action` (28), `composition` (43) |
| [Realize](TodaSheet/Realize.lean) | `family` (26), `realize` (41), `birman` (52), `inverse` (61), `resolvent` (71) |
| [Local](TodaSheet/Local.lean) | `complete` (22), `nearby` (31), `meromorphic` (56) |
| [Spectrum](TodaSheet/Spectrum.lean) | `on_sheet` (27), `isolated` (31), `classification` (43), `nonnegative` (56), `isolated_levels` (62), `zero` (74), `a4` (82) |
| [Projection](TodaSheet/Projection.lean) | `physical_resolvent` (22), `contour_rank` (33) |
| [Levels](TodaSheet/Levels.lean) | `finite_isolated` (19), `sector` (25), `union` (30), `a4_spectrum` (45) |

## Toda.Weight (22)

| Module | Theorems |
|---|---|
| [WeightBase](TodaSheet/WeightBase.lean) | `slices` (19), `ae_iff` (26), `integrals` (32), `column` (39), `column_bound` (46), `decay` (52), `dominated` (55), `integrals_complex` (61), `integrable_column` (65) |
| [WeightTower](TodaSheet/WeightTower.lean) | `tower_iff` (17), `eigenspace` (31), `lift_range` (41), `rank` (59) |
| [WeightBound](TodaSheet/WeightBound.lean) | `mass` (12), `bound` (25) |
| [WeightPack](TodaSheet/WeightPack.lean) | `pack_mem` (14), `pack` (25) |
| [WeightRange](TodaSheet/WeightRange.lean) | `range_plane` (15) |
| [WeightBlock](TodaSheet/WeightBlock.lean) | `block` (16) |
| [WeightRead](TodaSheet/WeightRead.lean) | `read` (12) |
| [Weight](TodaSheet/Weight.lean) | `maps` (15) |
| [WeightFactors](TodaSheet/WeightFactors.lean) | `factors` (16) |
