# Theorem index for milestone 15

The 83 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](SECTOR_GUIDE.md) for hypotheses and the [audit](audit-sector.txt) for dependencies.

```lean
import TodaSector

#check Toda.Sector.vacuum_sharp
#check Toda.Sector.numerical_strip
#check Toda.Sector.distance_bound
#check Toda.Sector.maximal
#check Toda.Sector.heat_formula
#check Toda.Sector.deform_heat
#check Toda.Sector.sectorial_heat
#check Toda.Sector.bounded_perturbation
#check Toda.Sector.comparison
#check Toda.Sector.trace_integral
#check Toda.Sector.relative_heat
#check Toda.Sector.determinant_heat
#check Toda.Sector.relative_perturbation
```

## Toda.Sector (83)

| Module | Theorems |
|---|---|
| [Base](TodaSector/Base.lean) | Contour definitions |
| [FourierMajorant](TodaSector/FourierMajorant.lean) | `line_integrable` (12) |
| [Fourier](TodaSector/Fourier.lean) | `scale_frequency` (20), `invert_scaled` (27), `inversion` (48) |
| [FourierPerturb](TodaSector/FourierPerturb.lean) | `perturb_range` (14), `perturb` (36) |
| [FourierPolynomial](TodaSector/FourierPolynomial.lean) | `affine_majorant` (12), `polynomial_int` (22) |
| [Inverse](TodaSector/Inverse.lean) | `deriv_R` (20), `lap_inverse` (37) |
| [FourierIntegral](TodaSector/FourierIntegral.lean) | `finite_pair_bound` (15), `integral_class` (46) |
| [Primitive](TodaSector/Primitive.lean) | `primitive` (18) |
| [RectFinite](TodaSector/RectFinite.lean) | `box` (21), `shift_contour` (27), `two_boxes` (45) |
| [RectIntegral](TodaSector/RectIntegral.lean) | `diagonal_cap` (16), `integral_basis` (24) |
| [RectRight](TodaSector/RectRight.lean) | `end_limit` (18), `right_limit` (32) |
| [RectTail](TodaSector/RectTail.lean) | `ray_limit` (16) |
| [FourierLimit](TodaSector/FourierLimit.lean) | `vertical_limit` (17) |
| [RectComparison](TodaSector/RectComparison.lean) | `shift_pair` (16), `difference_factor` (22), `sandwich` (37), `factor_norm` (50), `comparison` (56) |
| [Strip](TodaSector/Strip.lean) | `outside` (27), `bound` (58), `region` (62) |
| [PrimitiveLinear](TodaSector/PrimitiveLinear.lean) | `contour_smul` (15), `contour_sub` (21), `contour_eq_of_derivative` (34), `contour_map` (50) |
| [Rect](TodaSector/Rect.lean) | `outer_sides` (15), `split_vertical` (36), `deform` (48) |
| [Trace](TodaSector/Trace.lean) | `trace_sub` (20), `trace_smul` (27), `trace_integral` (35) |
| [Kernel](TodaSector/Kernel.lean) | `weight_norm` (18), `first_deriv` (21), `second_diff` (30), `first_bound` (38), `second_bound` (43) |
| [RectNumerical](TodaSector/RectNumerical.lean) | `unit_lower` (22), `numerical_lower` (35), `numerical_strip` (55), `outside_halfStrip` (70), `distance_bound` (77) |
| [Edges](TodaSector/Edges.lean) | `edge_int` (18), `side_cont` (32), `first_edge` (40), `second_edge` (44), `first_int` (49), `second_int` (54), `first_zero` (59), `reduce` (69) |
| [RectSector](TodaSector/RectSector.lean) | `quarter_angle` (20), `halfStrip_subset_wedge` (28), `numerical_wedge` (34), `outside_wedge` (38) |
| [Deform](TodaSector/Deform.lean) | `side_int` (19), `deform_second` (27) |
| [Frame](TodaSector/Frame.lean) | `trace_contour` (23) |
| [Vertical](TodaSector/Vertical.lean) | `left_exists` (19), `vertical_operator` (26) |
| [Formula](TodaSector/Formula.lean) | `heat_formula` (21), `deform_heat` (32) |
| [Maximal](TodaSector/Maximal.lean) | `maximal` (31), `sectorial_heat` (41) |
| [Geometry](TodaSector/Geometry.lean) | `sector_left` (19), `frame_bound` (25), `side_first` (37), `ray_first` (43) |
| [Vacuum](TodaSector/Vacuum.lean) | `vacuum_lower` (27), `vacuum_sharp` (40) |
| [Relative](TodaSector/Relative.lean) | `relative_contour` (24) |
| [Result](TodaSector/Result.lean) | `relative_integral` (28), `relative_heat` (39), `determinant_heat` (46) |
| [Perturbation](TodaSector/Perturbation.lean) | `bounded_perturbation` (21), `relative_perturbation` (35) |
