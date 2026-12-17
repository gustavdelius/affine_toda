module

public import Mathlib.Analysis.Meromorphic.NormalForm
public import Mathlib.Analysis.Analytic.IsolatedZeros
public import Mathlib.Analysis.Complex.Basic

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Set Metric
open scoped _root_.Classical

variable {f g h : ℂ → ℂ} {w : ℂ} {R M : ℝ}

/-- Extend f/g across their common zeros before applying harmonic analysis. -/
theorem extend_ratio (a : AnalyticOnNhd ℂ f univ) (b : AnalyticOnNhd ℂ g univ)
    (v : g 0 = 1) (e : ∀ z, meromorphicOrderAt f z = meromorphicOrderAt g z) :
    ∃ h : ℂ → ℂ, AnalyticOnNhd ℂ h univ ∧ (∀ z, h z ≠ 0) ∧ ∀ z, f z = h z * g z := by
  let h := toMeromorphicNFOn (f / g) univ
  have t : MeromorphicOn (f / g) univ := fun z hz =>
    (a z hz).meromorphicAt.div (b z hz).meromorphicAt
  have n (z : ℂ) : ∀ᶠ y in 𝓝[≠] z, g y ≠ 0 := by
    by_contra h0
    have u : ∃ᶠ y in 𝓝[≠] z, g y = 0 := h0
    have r := b.eqOn_zero_of_preconnected_of_frequently_eq_zero isPreconnected_univ
      (mem_univ z) u (mem_univ 0)
    exact one_ne_zero (v.symm.trans r)
  have q (z : ℂ) : meromorphicOrderAt h z = 0 := by
    have k := (b z (mem_univ z)).meromorphicAt
    have i := (meromorphicOrderAt_ne_top_iff_eventually_ne_zero k).mpr (n z)
    unfold h
    rw [meromorphicOrderAt_toMeromorphicNFOn t (mem_univ z),
      meromorphicOrderAt_div (a z (mem_univ z)).meromorphicAt k,e z]
    exact LinearOrderedAddCommGroupWithTop.sub_self_eq_zero_of_ne_top i
  have p : MeromorphicNFOn h univ := meromorphicNFOn_toMeromorphicNFOn (f / g) univ
  have d : AnalyticOnNhd ℂ h univ := fun z hz =>
    (p hz).meromorphicOrderAt_nonneg_iff_analyticAt.mp (q z).symm.le
  refine ⟨h,d,fun z => (p (mem_univ z)).meromorphicOrderAt_eq_zero_iff.mp (q z),fun z => ?_⟩
  have l : f =ᶠ[𝓝[≠] z] h * g := by
    filter_upwards [t.toMeromorphicNFOn_eq_self_on_nhdsNE (mem_univ z),n z] with y hy yn
    change f y = toMeromorphicNFOn (f / g) univ y * g y
    rw [hy,Pi.div_apply,div_mul_cancel₀ _ yn]
  exact ((a z (mem_univ z)).continuousAt.eventuallyEq_nhds_iff_eventuallyEq_nhdsNE
    ((d z (mem_univ z)).continuousAt.mul (b z (mem_univ z)).continuousAt)).mp l |>.eq_of_nhds

end Toda.ProdDet
