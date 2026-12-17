module

public import TodaContinuum.GreenVolterra
public import Mathlib.Topology.Instances.Matrix

/-! Uniform bounds for compactly supported quadrature. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}
variable {C : Type*} [Fintype C] {κ : C → ℂ} {P Q Y Z : C → ℝ → ℂ}

structure Bounds (κ : C → ℂ) (P Q : C → ℝ → ℂ) (A B : ℝ) : Prop where
  one : 1 ≤ B
  lower : ∀ s ∈ Set.Icc (-A) A, ∀ t ∈ Set.Icc (-A) A, ‖lowerK κ P Q s t‖ ≤ B
  incB : ∀ b, ∀ s ∈ Set.Icc (-A) A, ∀ t ∈ Set.Icc (-A) A, ‖inc κ P b s t‖ ≤ B
  outB : ∀ b, ∀ s ∈ Set.Icc (-A) A, ∀ t ∈ Set.Icc (-A) A, ‖out κ Q b s t‖ ≤ B

omit [IsFiniteMeasure μ] in
theorem bounds (v : Volterra κ P Q μ A Y Z) : ∃ B, Bounds κ P Q A B := by
  let D := Set.Icc (-A) A
  have d : IsCompact (D ×ˢ D) := isCompact_Icc.prod isCompact_Icc
  obtain ⟨a,ha⟩ := d.exists_bound_of_continuousOn (lower_cont κ P Q v.p v.q).continuousOn
  have p := v.p
  have q := v.q
  have u : Continuous (fun t : ℝ × ℝ => fun b => inc κ P b t.1 t.2) := by
    unfold inc
    fun_prop
  have w : Continuous (fun t : ℝ × ℝ => fun b => out κ Q b t.1 t.2) := by
    unfold out
    fun_prop
  obtain ⟨e,he⟩ := d.exists_bound_of_continuousOn u.continuousOn
  obtain ⟨f,hf⟩ := d.exists_bound_of_continuousOn w.continuousOn
  refine ⟨max (max 1 a) (max e f), ⟨le_sup_of_le_left le_sup_left,?_,?_,?_⟩⟩
  · intro s hs t ht
    exact (ha (s,t) ⟨hs,ht⟩).trans (le_sup_of_le_left le_sup_right)
  · intro b s hs t ht
    exact (norm_le_pi_norm (fun i => inc κ P i s t) b).trans
      ((he (s,t) ⟨hs,ht⟩).trans (le_sup_of_le_right le_sup_left))
  · intro b s hs t ht
    exact (norm_le_pi_norm (fun i => out κ Q i s t) b).trans
      ((hf (s,t) ⟨hs,ht⟩).trans (le_sup_of_le_right le_sup_right))

variable {B : ℝ} {n : ℕ} {l : ℝ → Fin n}

def budget (μ : Measure ℝ) (B : ℝ) := B * (μ.real Set.univ * B)

theorem read_sum (hl : Measurable l) (p : Fin n → ℝ)
    (h : ∀ i, p i ≤ B * weight μ l i * B) : ∑ i, p i ≤ budget μ B := by
  refine (Finset.sum_le_sum (fun i _ => h i)).trans_eq ?_
  rw [← Finset.sum_mul, ← Finset.mul_sum, mass hl, budget, mul_assoc]

theorem budget_bound (hl : Measurable l) (b : 1 ≤ B) :
    ∑ i, B * weight μ l i ≤ budget μ B := by
  exact read_sum hl (fun i => B * weight μ l i) fun i =>
    le_mul_of_one_le_right (mul_nonneg (zero_le_one.trans b) (weight_nn _ _ i)) b

end Toda.Green
