# Theorem index for milestone 20

The 53 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](README.md) for hypotheses and the [audit](audit-product.txt) for dependencies.

```lean
import TodaProduct

#check Toda.ProdDet.fredholm_product
#check Toda.ProdDet.determinant
#check Toda.ProdDet.hasProd
#check Toda.ProdDet.eigen_sum
#check Toda.ProdDet.mult_iff
#check Toda.ProdDet.countable_copies
#check Toda.ProdDet.repeated
#check Toda.ProdDet.locally_uniform
#check Toda.ProdDet.chapter_product
#check Toda.ProdDet.eigenProduct
#check Toda.ProdDet.lidskii
#check Toda.ProdDet.log_derivative
#check Toda.ProdDet.no_eigenvalues
#check Toda.ProdDet.unique
```

## Toda.ProdDet (53)

| Module | Theorems |
|---|---|
| [Canonical](TodaProduct/Canonical.lean) | `canonical_zero` (19), `copies_sum` (25), `scaled_sum` (30), `grouped` (34), `canonical_prod` (41), `canonical_copies` (45), `canonical_locally_uniform` (50), `canonical_entire` (63), `canonical_ne_zero` (70), `canonical_split` (76), `canonical_order` (90) |
| [Growth](TodaProduct/Growth.lean) | Growth and multiplicity definitions |
| [UniqueExtension](TodaProduct/UniqueExtension.lean) | `extend_ratio` (16) |
| [UniqueJensen](TodaProduct/UniqueJensen.lean) | `clean_radius` (15), `positive_mean` (28) |
| [UniquePoisson](TodaProduct/UniquePoisson.lean) | `kernel_bounds` (15), `harmonic_bound` (37) |
| [CanonicalTrace](TodaProduct/CanonicalTrace.lean) | `canonical_logDeriv_copies` (17), `canonical_logDeriv` (31), `canonical_deriv` (38), `lidskii_of_product` (46) |
| [Estimate](TodaProduct/Estimate.lean) | `factor_estimate` (16), `finite_estimate` (26), `tail_estimate` (35), `estimate` (43), `minimal_limit` (68) |
| [Hadamard](TodaProduct/Hadamard.lean) | `column_bound` (15), `orthogonal_bound` (41) |
| [SumRoot](TodaProduct/SumRoot.lean) | `root_trace` (18), `restrict_bound` (36), `partial_eigen_bound` (47) |
| [Unique](TodaProduct/Unique.lean) | `log_ratio_nonpos` (18), `unique` (57) |
| [Match](TodaProduct/Match.lean) | `canonical_minimal` (14), `normalized_order` (23), `same_orders` (29) |
| [Schmidt](TodaProduct/Schmidt.lean) | `gram_limit` (19), `schmidt_estimate` (43), `coupling_minimal` (68) |
| [Sum](TodaProduct/Sum.lean) | `real_partial` (13), `complex_partial` (29), `eigen_sum` (46) |
| [Result](TodaProduct/Result.lean) | `determinant` (18), `hasProd` (24), `fredholm_product` (30), `locally_uniform` (34), `repeated` (40) |
| [Application](TodaProduct/Application.lean) | `mult_iff` (16), `countable_copies` (25), `eigenProduct` (35) |
| [Chapter](TodaProduct/Chapter.lean) | `chapter_product` (27) |
| [Trace](TodaProduct/Trace.lean) | `lidskii` (15), `log_derivative` (20), `no_eigenvalues` (28) |
