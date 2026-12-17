module

public import TodaContinuum.GreenQuad
public import TodaContinuum.GreenVolterra

/-! A common error tending to zero for all channels and all node positions. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}
variable {C : Type*} [Fintype C] {κ : C → ℂ} {P Q Y Z : C → ℝ → ℂ}

def errs (μ : Measure ℝ) (s : ∀ n, Fin (N n) → ℝ) (l : ∀ n, ℝ → Fin (N n))
    (A : ℝ) (ε : ℕ → ℝ) (F : ℝ → ℝ → ℂ) : Prop :=
  ∀ n t, t ∈ Set.Icc (-A) A →
      ‖(∑ i, (weight μ (l n) i : ℂ) * F t (s n i)) - ∫ y, F t y ∂μ‖ ≤ ε n

theorem residuals (m : Mesh μ A x label) (v : Volterra κ P Q μ A Y Z) :
    ∃ ε : ℕ → ℝ, Tendsto ε atTop (𝓝 0) ∧ (∀ n, 0 ≤ ε n) ∧
      (∀ b, errs μ x label A ε (fun t s => lowerK κ P Q t s * Y b s)) ∧
      (∀ b, errs μ x label A ε (fun t s => Z b s * lowerK κ P Q s t)) := by
  have c := lower_cont κ P Q v.p v.q
  have left (b : C) := uniform m (F := fun t s => lowerK κ P Q t s * Y b s)
    (c.mul ((v.y b).comp continuous_snd))
  have right (b : C) := uniform m (F := fun t s => Z b s * lowerK κ P Q s t)
    (((v.z b).comp continuous_snd).mul (c.comp continuous_swap))
  choose e te pe he using left
  choose d td pd hd using right
  have p (b : C) (n : ℕ) := add_nonneg (pe b n) (pd b n)
  have t := tendsto_finsetSum Finset.univ fun b _ => (te b).add (td b)
  simp only [add_zero,Finset.sum_const_zero] at t
  have bnd (b : C) (n : ℕ) := Finset.single_le_sum
    (f := fun c => e c n + d c n) (fun i _ => p i n) (Finset.mem_univ b)
  exact ⟨_,t,fun n => Finset.sum_nonneg fun i _ => p i n,
    fun b n s hs => (he b n s hs).trans
      ((le_add_of_nonneg_right (pd b n)).trans (bnd b n)),
    fun b n s hs => (hd b n s hs).trans
      ((le_add_of_nonneg_left (pe b n)).trans (bnd b n))⟩

end Toda.Green
