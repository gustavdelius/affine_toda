# Theorem index for milestone 13

The 67 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](GENERATION_GUIDE.md) for hypotheses and the [audit](audit-generation.txt) for dependencies.

```lean
import TodaGeneration

#check Toda.Generation.laplacian
#check Toda.Generation.generate
#check Toda.Generation.potential_graph
#check Toda.Generation.norm_cont
#check Toda.Generation.vacuum_exists
#check Toda.Generation.soliton_exists
#check Toda.Generation.soliton_solution
#check Toda.Generation.soliton_unique
#check Toda.Generation.orbit_derivative
#check Toda.Generation.cyclic
#check Toda.Generation.continuum
#check Toda.Generation.error_function
#check Toda.Generation.shift_independent
```

## Toda.Generation (67)

| Module | Theorems |
|---|---|
| [Base](TodaGeneration/Base.lean) | Definitions |
| [FreeUnique](TodaGeneration/FreeUnique.lean) | `operator_unique` (15), `unique` (42) |
| [FreeScalar](TodaGeneration/FreeScalar.lean) | `scalar_resolvent` (21), `zero_free` (33), `Solves.graph` (38), `Solves.injective` (50) |
| [FreeOrbit](TodaGeneration/FreeOrbit.lean) | `derivative_from_right` (16), `orbit_invariant` (38), `orbit_derivative` (52) |
| [GenImports](TodaGeneration/GenImports.lean) | Definitions |
| [Laplace](TodaGeneration/Laplace.lean) | `lap_bound` (19), `lap_int` (31) |
| [Potential](TodaGeneration/Potential.lean) | `mass_apply` (22), `mass_range` (29), `mass_factors` (42), `vacuum_graph` (51), `potential_graph` (59) |
| [SmoothBound](TodaGeneration/SmoothBound.lean) | `bound_int` (17), `phase_norm` (28), `phase_diff` (30), `modulus_meas` (37), `modulus_int` (41), `modulus_zero` (45), `fourier_bound` (58), `norm_of_fourier` (74) |
| [SmoothTail](TodaGeneration/SmoothTail.lean) | `time_triangle` (15) |
| [FreeDense](TodaGeneration/FreeDense.lean) | `Solves.schwartz` (16), `Solves.dense` (35) |
| [GenMap](TodaGeneration/GenMap.lean) | `map_of_inverse` (16), `Realizes.perturb` (46) |
| [Orbit](TodaGeneration/Orbit.lean) | `lap_map` (19), `commute` (43), `shifted` (55) |
| [SmoothMoment](TodaGeneration/SmoothMoment.lean) | `moment_int` (23), `lap_squared` (42) |
| [FreePlane](TodaGeneration/FreePlane.lean) | `remove_commute` (29), `dense_restriction` (41), `laplacian` (53) |
| [GenDissipative](TodaGeneration/GenDissipative.lean) | `Realizes.maximal` (18), `maximal_map` (49) |
| [LapGraph](TodaGeneration/LapGraph.lean) | `derivative` (20), `lap_graph` (39) |
| [SmoothFourier](TodaGeneration/SmoothFourier.lean) | `real_fourier` (17), `orbit_int` (29), `orbit_transform` (42) |
| [GenSemigroup](TodaGeneration/GenSemigroup.lean) | `realize_semigroup` (14), `generate` (43) |
| [Vertical](TodaGeneration/Vertical.lean) | `vertical_inverse` (19), `lap_estimate` (30), `vacuum_decay` (43), `soliton_decay` (53) |
| [SmoothResult](TodaGeneration/SmoothResult.lean) | `norm_cont` (19) |
| [Strong](TodaGeneration/Strong.lean) | `sharp` (19), `bounded` (27), `vacuum_strong` (36), `soliton_strong` (43) |
| [Existence](TodaGeneration/Existence.lean) | `evolution` (20), `vacuum_exists` (27), `vacuum_solution` (34), `vacuum_unique` (37), `soliton_exists` (43), `soliton_solution` (51), `soliton_unique` (55) |
| [Result](TodaGeneration/Result.lean) | `cyclic` (29), `continuum` (33), `error_function` (37), `trace_class` (44), `shift_independent` (48) |
