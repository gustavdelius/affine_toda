# Theorem index for milestone 19

The 62 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](MULTIPLICITY_GUIDE.md) for hypotheses and the [audit](audit-multiplicity.txt) for dependencies.

```lean
import TodaMultiplicity

#check Toda.Mult.multiplicity
#check Toda.Mult.projection_count
#check Toda.Mult.range_root
#check Toda.Mult.projection_trace
#check Toda.Mult.frequent_count
#check Toda.Mult.net_count
#check Toda.Mult.factor_count
#check Toda.Mult.channel_count
#check Toda.Mult.vacuum
#check Toda.Mult.physical_count
#check Toda.Mult.longest_chain
#check Toda.Mult.simple_zero
#check Toda.Mult.coupling_order
#check Toda.Mult.eigenvalue_order
#check Toda.Mult.isolated_slit
#check Toda.Mult.slit_multiplicity
#check Toda.Mult.chapter_count
#check Toda.Mult.spectral_chain
```

## Toda.Mult (62)

| Module | Theorems |
|---|---|
| [Bound](TodaMultiplicity/Bound.lean) | `local_bound` (21) |
| [Circle](TodaMultiplicity/Circle.lean) | `compact_bound` (14), `circle_trace` (33), `residue` (53) |
| [CircleCoupling](TodaMultiplicity/CircleCoupling.lean) | `inv_meromorphic` (21), `inv_equation` (32), `inv_resolves` (41), `inv_bound` (50) |
| [RankCoupling](TodaMultiplicity/RankCoupling.lean) | `kernel_lift` (14), `coupling_step` (37), `coupling_tower` (51), `coupling_root` (77) |
| [Mero](TodaMultiplicity/Mero.lean) | `free_analytic` (21), `resolves` (26), `birman_regular` (39), `frequent_regular` (49), `meromorphic` (55) |
| [RankPower](TodaMultiplicity/RankPower.lean) | `kerPower_succ` (26), `kerPower_mono` (35), `mem_kerPower` (50), `shift_graph` (68), `tower_iff` (84), `mem_rootSpace` (97) |
| [Rank](TodaMultiplicity/Rank.lean) | `projection_rank` (16) |
| [MeroPole](TodaMultiplicity/MeroPole.lean) | `eigen_pole` (23), `nilpotence_bound` (42), `pole` (55), `pole_order` (58) |
| [RankChain](TodaMultiplicity/RankChain.lean) | `chain_ker` (20), `chain_exists` (33), `shift_apply` (52), `chain_iff` (57), `sharp_chain` (73) |
| [RankStable](TodaMultiplicity/RankStable.lean) | `part_kernel` (18), `stabilization` (33) |
| [Projection](TodaMultiplicity/Projection.lean) | `projection_count` (28), `Count.range_eq` (47) |
| [Jacobi](TodaMultiplicity/Jacobi.lean) | `scaled_class` (20), `coupling_trace` (24), `coupling_projection` (39) |
| [Multiplicity](TodaMultiplicity/Multiplicity.lean) | `small_circles` (28), `range_root` (39), `multiplicity` (45), `projection_trace` (52) |
| [Coupling](TodaMultiplicity/Coupling.lean) | `coupling_order` (19), `eigenvalue_order` (29) |
| [Jordan](TodaMultiplicity/Jordan.lean) | `longest_chain` (30), `simple_zero` (46) |
| [Net](TodaMultiplicity/Net.lean) | `frequent_count` (26), `net_count` (35), `channel_count` (46) |
| [Physical](TodaMultiplicity/Physical.lean) | `free_graph` (28), `perturbed_graph` (35), `factor_count` (53) |
| [Sheet](TodaMultiplicity/Sheet.lean) | `vacuum` (24), `physical_count` (53) |
| [Isolation](TodaMultiplicity/Isolation.lean) | `slit_connected` (24), `left_regular` (41), `isolated_slit` (64) |
| [Result](TodaMultiplicity/Result.lean) | `slit_multiplicity` (29), `chapter_count` (45), `spectral_chain` (54) |
