module

public import TodaContinuum.GreenQuad
public import TodaContinuum.GreenVolterra

/-! The only discontinuity in a cut moment occurs at the origin.
Non-atomicity is needed at this single point. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}
variable {C : Type*} [Fintype C] {κ : C → ℂ} {P Q Y Z : C → ℝ → ℂ}

theorem piece (m : Mesh μ A x label) (z : μ {0} = 0)
    {f g : ℝ → ℂ} (a : Continuous f) (b : Continuous g) :
    Tendsto (fun n => ∑ i, (weight μ (label n) i : ℂ) * (if x n i < 0 then f (x n i) else g (x n i)))
      atTop (𝓝 (∫ y, if y < 0 then f y else g y ∂μ)) := by
  let u := fun y : ℝ => if y < 0 then f y else g y
  have h : ∀ᵐ y ∂μ, ContinuousAt u y := by
    have nz : ∀ᵐ y ∂μ, y ≠ 0 := by
      rw [ae_iff]
      exact (congrArg μ (show {a : ℝ | ¬a ≠ 0} = {0} by ext; simp)).trans z
    filter_upwards [nz] with y hy
    rcases hy.lt_or_gt with h|h
    · apply a.continuousAt.congr
      filter_upwards [gt_mem_nhds h] with t ht
      simp [u,show t < 0 from ht]
    · apply b.continuousAt.congr
      filter_upwards [lt_mem_nhds h] with t ht
      simp [u,not_lt.mpr (show 0 < t from ht).le]
  obtain ⟨U,e⟩ := (isCompact_Icc (a := -A) (b := A)).exists_bound_of_continuousOn a.continuousOn
  obtain ⟨V,d⟩ := (isCompact_Icc (a := -A) (b := A)).exists_bound_of_continuousOn b.continuousOn
  have bound (t) (ht : t ∈ Set.Icc (-A) A) : ‖u t‖ ≤ max U V := by
    unfold u
    split
    · exact (e t ht).trans (le_max_left _ _)
    · exact (d t ht).trans (le_max_right _ _)
  simpa only [Complex.real_smul] using! converge m h bound

theorem left_moment (m : Mesh μ A x label) (z : μ {0} = 0)
    (v : Volterra κ P Q μ A Y Z) {r : ℝ → ℝ} (c : Continuous r) (i b : C) :
    Tendsto (fun n => ∑ j, (weight μ (label n) j : ℂ) * leftFn κ Q Y r i b (x n j))
      atTop (𝓝 (∫ y, leftFn κ Q Y r i b y ∂μ)) := by
  have q := v.q
  have y := v.y
  exact piece m z (f := fun t => out κ Q i t (r t) * Y b t) (g := fun _ => 0)
    (by unfold out; fun_prop) continuous_const

theorem right_moment (m : Mesh μ A x label) (z : μ {0} = 0)
    (v : Volterra κ P Q μ A Y Z) {r : ℝ → ℝ} (c : Continuous r) (i b : C) :
    Tendsto (fun n => ∑ j, (weight μ (label n) j : ℂ) * rightFn κ P Z r i b (x n j))
      atTop (𝓝 (∫ y, rightFn κ P Z r i b y ∂μ)) := by
  have p := v.p
  have w := v.z
  exact piece m z (f := fun _ => 0) (g := fun t => Z b t * inc κ P i t (r t))
    continuous_const (by unfold inc; fun_prop)

end Toda.Green
