# Theorem index for milestone 16

The 75 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](CHANNEL_GUIDE.md) for hypotheses and the [audit](audit-channel.txt) for dependencies.

```lean
import TodaChannel

#check Toda.Channel.product_level
#check Toda.Channel.expansion
#check Toda.Channel.level_axis
#check Toda.Channel.momentum_inverse
#check Toda.Channel.momentum_deriv
#check Toda.Channel.stieltjes
#check Toda.Channel.phase_pole
#check Toda.Channel.phase_continuum
#check Toda.Channel.single_level
#check Toda.Channel.full_line_residues
#check Toda.Channel.lower_iff
#check Toda.Channel.lower_order
#check Toda.Channel.weighted_residue
#check Toda.Channel.level_expression
#check Toda.Channel.large_frame
#check Toda.Channel.mass_formula
#check Toda.Channel.net_count
#check Toda.Channel.perturbation_count
```

## Toda.Channel (75)

| Module | Theorems |
|---|---|
| [Boundary](TodaChannel/Boundary.lean) | `split_phase` (50), `phase_change` (60), `phase_subtract` (68), `phase_scale` (80), `phase_sum` (92) |
| [RationalBase](TodaChannel/RationalBase.lean) | `factor_mero` (25), `linear_order` (29), `factor_order` (42), `order_reflect` (57), `order_regular` (72), `factor_deriv` (83) |
| [Residue](TodaChannel/Residue.lean) | `pole_realizes` (21), `pole_flow` (32), `pole_numerical` (55), `pole_resolvent` (64), `pole_contour` (73), `phase_pole` (91) |
| [StieltjesBase](TodaChannel/StieltjesBase.lean) | `poisson_factor` (16), `poisson_lower` (21), `poisson_ne` (27), `poisson_raw_int` (31), `poisson_int` (48) |
| [Momentum](TodaChannel/Momentum.lean) | `frame_separation` (17), `frame_avoid` (30), `pole_good` (34), `frame_slit` (45), `right_sqrt` (52), `momentum_sq` (59), `momentum_deriv` (64), `momentum_inverse` (71) |
| [Rational](TodaChannel/Rational.lean) | `mem_lowerRoots` (16), `lower_parts` (25), `pair_quotient` (52), `expansion` (61) |
| [RationalPoly](TodaChannel/RationalPoly.lean) | `polynomial_factors` (17), `quotient_factors` (24), `reduced_factors` (50) |
| [ResidueFubini](TodaChannel/ResidueFubini.lean) | `frame_gap` (23), `integrable_jointPole` (37), `line_mixture` (53), `phase_continuum` (77) |
| [StieltjesLog](TodaChannel/StieltjesLog.lean) | `poisson_deriv` (17), `poisson_limit` (32), `poisson_raw` (56) |
| [RationalAxis](TodaChannel/RationalAxis.lean) | `level_axis` (13), `level_even` (21) |
| [RationalProduct](TodaChannel/RationalProduct.lean) | `reduced_product` (12), `product_level` (25) |
| [Stieltjes](TodaChannel/Stieltjes.lean) | `stieltjes` (11) |
| [Transform](TodaChannel/Transform.lean) | `pair_split` (18), `pair_chain` (41), `density_integrable` (52) |
| [Level](TodaChannel/Level.lean) | `divisor_exists` (26), `signed_energy` (42), `real_regular` (47), `continuum_sum` (52), `on_frame` (78) |
| [Evaluate](TodaChannel/Evaluate.lean) | `phase_pair` (13), `phase_level` (25), `single_level` (36) |
| [Orders](TodaChannel/Orders.lean) | `lower_iff` (16), `lower_order` (29), `level_expression` (34) |
| [HalfLine](TodaChannel/HalfLine.lean) | `half_line` (16), `full_line_residues` (36) |
| [Mass](TodaChannel/Mass.lean) | `large_frame` (22), `mass_split` (41), `mass_formula` (60) |
| [Weighted](TodaChannel/Weighted.lean) | `simple_log_pole` (14), `order_limit` (19), `weighted_residue` (49) |
| [Net](TodaChannel/Net.lean) | `level_hypotheses` (31), `trace_levels` (52), `net_count` (66) |
| [Perturbation](TodaChannel/Perturbation.lean) | `perturbation_count` (20) |
