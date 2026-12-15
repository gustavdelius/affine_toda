import PeriodicTrace
open MeasureTheory Matrix Toda.Density
open scoped ENNReal RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder
variable {R J : Type} [Fintype R] [DecidableEq R] [Fintype J] {T W : ℕ}

open Toda.Transfer

theorem trace_factor (T : ℕ) (a : ℝ) {n : J → ℝ} (hn : ∀ j, 0 ≤ n j)
    {z : Fin (W+1) → J → ℝ} (hz : ∀ i j, 0 ≤ z i j) (q : J → Field R) :
    let U := transferStep W R (multiplier a hn hz q)
    let K := transferStep W R (freeHalf _)
    let Z := partition (covariance R (green T W))
      (activity a n (fun i : Site T W => z i.2)) (atSites (Site T W) q)
    ∃ c : ℝ, 0 < c ∧ tr (K^(T+1)) = (c : ℂ) ∧ tr (U^(T+1)) = (c : ℂ) * Z := by
  intro U K Z
  obtain ⟨c,hc,he,h⟩ := normalization T W R
  refine ⟨c,hc,(free_trace T W R).trans he,?_⟩
  unfold U Z partition
  rw [step_trace]
  simp_rw [full_step]
  apply h
  unfold weight vertex
  fun_prop

/-- Cyclic transfer formula on the actual Dirichlet cylinder with T+1
time slices. The trace is the sum in a Hilbert basis. Both powers have
finite Tau Ceti nuclear gauge, including the one-slice case. -/
theorem cyclic_trace (T : ℕ) (a : ℝ) {n : J → ℝ} (hn : ∀ j, 0 ≤ n j)
    {z : Fin (W+1) → J → ℝ} (hz : ∀ i j, 0 ≤ z i j) (q : J → Field R) :
    let U := transferStep W R (multiplier a hn hz q)
    let K := transferStep W R (freeHalf _)
    let Z := partition (covariance R (green T W))
      (activity a n (fun i : Site T W => z i.2)) (atSites (Site T W) q)
    (U^(T+1)).nuclearENorm < ∞ ∧ (K^(T+1)).nuclearENorm < ∞ ∧
      (∃ c : ℝ, 0 < c ∧ tr (K^(T+1)) = (c : ℂ)) ∧
      Z = tr (U^(T+1)) / tr (K^(T+1)) := by
  intro U K Z
  obtain ⟨c,hc,hK,hU⟩ := trace_factor T a hn hz q
  refine ⟨Pair.nuclear_power _ _,Pair.nuclear_power _ _,⟨c,hc,hK⟩,?_⟩
  change tr (K^(T+1)) = (c:ℂ) at hK
  change tr (U^(T+1)) = (c:ℂ) * Z at hU
  rw [hK,hU,mul_div_cancel_left₀ _ (Complex.ofReal_ne_zero.mpr hc.ne')]

/-- Coulomb-gas positivity applies to the trace itself for every positive power. -/
theorem trace_positive (T : ℕ) (a : ℝ) {n : J → ℝ} (hn : ∀ j, 0 ≤ n j)
    {z : Fin (W+1) → J → ℝ} (hz : ∀ i j, 0 ≤ z i j) (q : J → Field R) :
    ∃ r : ℝ, 0 < r ∧ tr (transferStep W R (multiplier a hn hz q) ^ (T+1)) = (r : ℂ) := by
  obtain ⟨c,hc,_,hU⟩ := trace_factor T a hn hz q
  have h := positivity (T := T) (W := W) a hn
    (z := fun u => z u.2) (fun u j => hz u.2 j) q
  refine ⟨_,mul_pos hc h.2.2.2,hU.trans ?_⟩
  rw [h.2.2.1, Complex.ofReal_mul]

theorem slice_countable {D : Type} [Fintype D] (ν : Measure (Field D)) [IsProbabilityMeasure ν] :
    SecondCountableTopology (Slice ν) := by
  have hp : Fact ((2 : ℝ≥0∞) ≠ ∞) := ⟨by norm_num⟩
  have hs : MeasureTheory.IsSeparable ν := by infer_instance
  exact Lp.SecondCountableTopology (p := 2) (μ := ν) (E := ℂ)

/-- Every Hilbert basis gives the same absolutely convergent diagonal sum. -/
theorem step_basis {R : Type} [Fintype R] [DecidableEq R] (T W : ℕ)
    (m : Factor (Site 0 W × R)) {I : Type} (b : HilbertBasis I ℂ (Slice (rowLaw W R))) :
    let U := transferStep W R m
    Summable (fun i => ‖inner ℂ (b i) ((U^(T+1)) (b i))‖) ∧
      HasSum (fun i => inner ℂ (b i) ((U^(T+1)) (b i))) (tr (U^(T+1))) := by
  intro U
  have hsc := slice_countable (rowLaw W R)
  have ht := (m.pair (rowLaw W R)).diagonal b (U^T)
  unfold U transferStep
  rw [Pair.tr_power,pow_succ]
  exact ⟨ht.summable.norm, ht⟩

end Toda.Cylinder
