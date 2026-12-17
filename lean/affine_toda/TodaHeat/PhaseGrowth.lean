module

public import Mathlib.Analysis.Normed.Operator.BanachSteinhaus
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Topology.Order.Compact

/-! Uniform boundedness on the first unit interval and iteration of the
semigroup law give an exponential norm estimate for all positive times. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Set
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
  {U : ℝ → E →L[ℂ] E}

theorem growth (law : ∀ t u : ℝ, 0 < t → 0 < u → U (t+u) = U t * U u) (e : U 0 = 1)
    (c : ∀ f, ContinuousOn (fun t => U t f) (Ici 0)) :
    ∃ C ω : ℝ, 0 ≤ C ∧ ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t) := by
  have pointwise (x : E) : ∃ B : ℝ, ∀ t : Icc (0:ℝ) 1, ‖U t x‖ ≤ B := by
    have u : ContinuousOn (fun t => ‖U t x‖) (Icc (0:ℝ) 1) :=
      (c x).norm.mono (fun _ h => h.1)
    obtain ⟨B,b⟩ := isCompact_Icc.bddAbove_image u
    exact ⟨B,fun t => b (mem_image_of_mem _ t.property)⟩
  obtain ⟨B,b⟩ := banach_steinhaus (g := fun t : Icc (0:ℝ) 1 => U t) pointwise
  let C := max 1 B
  have d : 1 ≤ C := le_max_left _ _
  have p : 0 < C := zero_lt_one.trans_le d
  have h (t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) : ‖U t‖ ≤ C :=
    (b ⟨t,ht⟩).trans (le_max_right _ _)
  have step (x : ℝ) (hx : 0 ≤ x) : U (x+1) = U x * U 1 := by
    rcases hx.eq_or_lt with z|z
    · rw [← z,e,one_mul,zero_add]
    exact law x 1 z zero_lt_one
  have iter (r : ℝ) (hr : r ∈ Icc (0:ℝ) 1) (n : ℕ) :
      ‖U (r+n)‖ ≤ C * Real.exp (Real.log C * n) := by
    induction n with
    | zero => simpa using h r hr
    | succ n ih =>
      rw [Nat.cast_succ,← add_assoc,step _ (add_nonneg hr.1 (Nat.cast_nonneg n)),
        mul_add,mul_one,Real.exp_add,Real.exp_log p,← mul_assoc]
      exact (norm_mul_le _ _).trans (mul_le_mul ih (h 1 ⟨zero_le_one,le_rfl⟩)
        (norm_nonneg _) (by positivity))
  refine ⟨C,Real.log C,p.le,fun t ht => ?_⟩
  have u := Nat.floor_le ht.le
  have v := Nat.lt_floor_add_one t
  have q := iter (t-⌊t⌋₊) ⟨sub_nonneg.mpr u,by linarith⟩ ⌊t⌋₊
  rw [sub_add_cancel] at q
  exact q.trans (mul_le_mul_of_nonneg_left
    (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left u (Real.log_nonneg d))) p.le)

end Toda.Heat
