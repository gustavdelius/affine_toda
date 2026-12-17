# Theorem index for milestone 18

The 87 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](FREDHOLM_GUIDE.md) for hypotheses and the [audit](audit-fredholm.txt) for dependencies.

```lean
import TodaFredholm

#check Toda.Fred.section_limit
#check Toda.Fred.det_mul
#check Toda.Fred.det_unit
#check Toda.Fred.hs_sylvester
#check Toda.Fred.det_bound
#check Toda.Fred.det_lipschitz
#check Toda.Fred.analytic_limit
#check Toda.Fred.jacobi
#check Toda.Fred.Ideals.analytic
#check Toda.Fred.regular
#check Toda.Fred.zero_iff
#check Toda.Fred.resolvent_trace
#check Toda.Fred.determinant_order
#check Toda.Fred.eigen_iff_positive
#check Toda.Fred.isolated
#check Toda.Fred.heat_count
#check Toda.Fred.spectral_support
#check Toda.Fred.net_theorem
```

## Toda.Fred (87)

| Module | Theorems |
|---|---|
| [Atom](TodaFredholm/Atom.lean) | `controlled_expansion` (16), `expansion` (58), `trace_bound` (66), `trace_expansion` (75), `atomic_det` (86), `section_limit` (99) |
| [First](TodaFredholm/First.lean) | `term_zero` (13), `term_one` (17), `first_bound` (22) |
| [AtomEntire](TodaFredholm/AtomEntire.lean) | `scaled_term` (14), `kernel_entire` (24) |
| [AtomRank](TodaFredholm/AtomRank.lean) | `det_rankOne` (16), `det_zero` (27), `rankOne_class` (31), `neg_comp_class` (37), `det_unit_of_mul` (47) |
| [Hilbert](TodaFredholm/Hilbert.lean) | `hs_energy` (23), `hs_of_basis` (26), `hs_left` (33), `hs_entries` (39), `hs_norm_mul` (46), `hs_right` (54), `hs_adjoint` (63), `hs_expansion` (70), `hs_columns_le` (87), `hs_nuclear_le` (95), `hs_product` (109), `hs_bound` (113), `hs_cycle_basis` (130), `hs_trace` (151), `hs_cycle` (155) |
| [FirstSchwarz](TodaFredholm/FirstSchwarz.lean) | `schwarz_limit` (15), `section_differentiable` (46) |
| [FirstOrder](TodaFredholm/FirstOrder.lean) | `level_punctured` (15), `physical_order` (33) |
| [Moving](TodaFredholm/Moving.lean) | `compressed` (19), `projection_apply` (49), `projection_tendsto` (54), `moving` (64) |
| [AtomMajor](TodaFredholm/AtomMajor.lean) | `section_bound` (15) |
| [AtomBound](TodaFredholm/AtomBound.lean) | `det_bound` (16) |
| [FirstResolvent](TodaFredholm/FirstResolvent.lean) | `free_continuous` (17), `free_near` (20), `free_left` (24), `free_right` (30), `free_step` (38), `transport` (46), `free_factor` (74) |
| [HilbertKonno](TodaFredholm/HilbertKonno.lean) | `birman_unit` (20), `konno_difference` (37), `konno_trace` (54) |
| [HilbertSwap](TodaFredholm/HilbertSwap.lean) | `hs_sylvester` (19) |
| [Product](TodaFredholm/Product.lean) | `finite_mul` (18), `pair_entry` (32), `shift_bound` (48) |
| [AtomContinuity](TodaFredholm/AtomContinuity.lean) | `line_bound` (16), `det_lipschitz` (31), `det_tendsto` (67) |
| [FirstAnalytic](TodaFredholm/FirstAnalytic.lean) | `analytic_limit` (13) |
| [Linearize](TodaFredholm/Linearize.lean) | `scaled_bound` (18), `first_deriv` (36) |
| [Local](TodaFredholm/Local.lean) | `Ideals.move` (28), `Ideals.local_bound` (32) |
| [Multiply](TodaFredholm/Multiply.lean) | `det_mul` (18) |
| [Derivative](TodaFredholm/Derivative.lean) | `sandwich_deriv` (19) |
| [AtomUnit](TodaFredholm/AtomUnit.lean) | `det_unit` (13) |
| [AtomCoupling](TodaFredholm/AtomCoupling.lean) | `coupling_entire` (17), `coupling_discrete` (51) |
| [AtomJacobi](TodaFredholm/AtomJacobi.lean) | `jacobi_factor` (17), `jacobi_deriv` (22), `jacobi` (38) |
| [FirstLog](TodaFredholm/FirstLog.lean) | `determinant_deriv` (20), `log_deriv` (41) |
| [HilbertEigen](TodaFredholm/HilbertEigen.lean) | `det_kernel` (17), `det_eigen` (43) |
| [Perturbation](TodaFredholm/Perturbation.lean) | `Ideals.analytic` (23), `regular` (34), `zero_iff` (39), `resolvent_trace` (45), `log_identity` (54) |
| [Result](TodaFredholm/Result.lean) | `determinant_order` (25), `spectrum_nonnegative` (33), `spectral_support` (48), `heat_count` (68), `net_theorem` (85) |
| [Zeros](TodaFredholm/Zeros.lean) | `isolated` (27), `eigen_iff_positive` (37) |
