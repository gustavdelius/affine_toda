# Theorem index for milestone 17

The 92 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](WELL_GUIDE.md) for hypotheses and the [audit](audit-well.txt) for dependencies.

```lean
import TodaWell

#check Toda.Well.normalized_interval
#check Toda.Well.normalized_product
#check Toda.Well.normalized_order
#check Toda.Well.normalized_threshold
#check Toda.Well.width_mem
#check Toda.Well.level_erf
#check Toda.Well.error_function
#check Toda.Well.reflectionless
#check Toda.Well.bound_mode
#check Toda.Well.spatial_phase
#check Toda.Well.reduce_graph
#check Toda.Well.poschl_teller
#check Toda.Well.as_wells
#check Toda.Well.konno_inverse
#check Toda.Well.product_spectrum
#check Toda.Well.spectral_support
#check Toda.Well.part_three
```

## Toda.Well (92)

| Module | Theorems |
|---|---|
| [Plane](TodaWell/Plane.lean) | `two_sum` (9), `two_cases` (14) |
| [WavesBase](TodaWell/WavesBase.lean) | `bump_eq` (17), `potential_bump` (22), `slope_deriv` (25), `bump_deriv` (37), `slope_left` (41), `slope_right` (52) |
| [Roots](TodaWell/Roots.lean) | `reduced_order_sum` (25), `channel_nonzero` (36), `bounded_product` (41), `interval_regular` (53), `bounded_level` (68) |
| [SpectrumBirman](TodaWell/SpectrumBirman.lean) | `graph_criterion` (17), `konno_inverse` (39), `birman_resolvent` (49) |
| [Scalar](TodaWell/Scalar.lean) | `second_eq` (20), `neg_regular` (52), `reduce_graph` (60), `scalar_flow` (91) |
| [Kink](TodaWell/Kink.lean) | `mode_zero` (21), `mode_one` (23), `kink_tau` (28), `kink_regular` (33), `well_shape` (38), `weight_sum_aux` (45), `weight_sum` (59) |
| [Waves](TodaWell/Waves.lean) | `plane_deriv` (16), `jost_deriv` (20), `jost_second` (26), `jost_equation` (35), `jost_ratio` (44), `jost_left` (50), `jost_right` (59), `reflectionless` (64) |
| [WavesBound](TodaWell/WavesBound.lean) | `bound_deriv` (14), `bound_equation` (21), `bump_integrable` (31), `bump_mass` (45), `bound_mode` (50) |
| [RootsFactor](TodaWell/RootsFactor.lean) | `paired_negative` (16), `paired_constant` (23), `signed_product` (46) |
| [Spectrum](TodaWell/Spectrum.lean) | `outside_physical` (17), `order_energy` (27), `level_nonzero` (40), `determinant_nonzero` (56), `resolvent_outside` (64), `spectrum_nonnegative` (68) |
| [Widths](TodaWell/Widths.lean) | `width_root` (17), `recover` (25), `width_mem` (29), `width_injective` (44), `signed_order` (50), `opposite` (54) |
| [Translate](TodaWell/Translate.lean) | `translate_deriv` (20), `translate_zero` (30), `translate_graph` (33), `translate_flow` (47) |
| [Action](TodaWell/Action.lean) | `two_action` (20), `well_action` (26), `free_action` (32), `kink_flow` (46), `flat_flow` (50), `kink_trace` (53) |
| [WavesDensity](TodaWell/WavesDensity.lean) | `normalized_sq` (20), `unit_mass` (24), `excess_eq` (30), `excess_mass` (45), `spatial_phase` (51) |
| [SpectrumProduct](TodaWell/SpectrumProduct.lean) | `product_unit` (23), `vacuum_resolvent` (38), `product_spectrum` (54) |
| [Erf](TodaWell/Erf.lean) | `real_pair` (16), `level_erf` (33), `contribution_erf` (47) |
| [RootsScale](TodaWell/RootsScale.lean) | `normalized_change` (16), `normalized_interval` (27), `normalized_order` (45), `normalized_threshold` (49), `normalized_product` (57) |
| [SpectrumSupport](TodaWell/SpectrumSupport.lean) | `physical_order` (19), `zero_support` (35), `spectral_support` (57) |
| [Heat](TodaWell/Heat.lean) | `well_flow` (20), `free_flow` (27), `well_trace` (33), `poschl_teller` (41), `as_wells` (51) |
| [Trace](TodaWell/Trace.lean) | `error_function` (20) |
| [Result](TodaWell/Result.lean) | `sum_wells` (25), `part_three` (33) |
