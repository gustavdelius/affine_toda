module

public import TodaContinuum.GreenTrial
public import TodaContinuum.GreenMoments

/-! Consistency of the actual sampled Volterra columns with the cut data. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}
variable {C : Type*} [Fintype C] {κ : C → ℂ} {P Q Y Z : C → ℝ → ℂ}
variable {n : ℕ} (s : Fin n → ℝ) (w : Fin n → ℝ)

open Matrix Toda.Wronskian

omit [Fintype C] in
theorem left_eval (κ : C → ℂ) (P Q Y : C → ℝ → ℂ) (i b : C) (r : ℝ → ℝ) :
    (outgoing κ (r ∘ s) (grid P Q s w).Q * west s * refL Y s) i b =
      ∑ j, (w j : ℂ) * leftFn κ Q Y r i b (s j) := by
  rw [Matrix.mul_apply]
  apply Finset.sum_congr rfl
  intro j _
  simp only [west,mul_diagonal,Pais.outgoing,out,refL,of_apply,leftFn,Function.comp_apply]
  split <;> ring

omit [Fintype C] in
theorem right_eval (κ : C → ℂ) (P Q Z : C → ℝ → ℂ) (i b : C) (r : ℝ → ℝ) :
    (refR Z s w * east s * incoming κ (r ∘ s) (grid P Q s w).P) b i =
      ∑ j, (w j : ℂ) * rightFn κ P Z r i b (s j) := by
  rw [Matrix.mul_apply]
  apply Finset.sum_congr rfl
  intro j _
  simp only [east,mul_diagonal,refR,Pais.incoming,of_apply,rightFn,inc,Function.comp_apply]
  split <;> ring

theorem approximates [DecidableEq C] {f g : C → Wave C}
    (m : Mesh μ A x label) (z : μ {0} = 0)
    (v : Volterra κ P Q μ A Y Z) (cut : Cut κ P Q μ Y Z f g) :
    Approximates κ f g (fun n => grid P Q (x n) (weight μ (label n))) := by
  obtain ⟨B,c⟩ := bounds v
  obtain ⟨ε,t,p,l,r⟩ := residuals m v
  let u := trial m v c p l r
  have L (i b) (a : ℝ → ℝ) (ca : Continuous a) :
      Tendsto (fun n => (outgoing κ (a ∘ x n) (grid P Q (x n) (weight μ (label n))).Q *
          west (x n) * refL Y (x n)) i b)
        atTop (𝓝 (∫ y, leftFn κ Q Y a i b y ∂μ)) := by
    exact (left_moment m z v ca i b).congr' (Eventually.of_forall fun n =>
      (left_eval (x n) (weight μ (label n)) κ P Q Y i b a).symm)
  have R (i b) (a : ℝ → ℝ) (ca : Continuous a) :
      Tendsto (fun n => (refR Z (x n) (weight μ (label n)) * east (x n) *
          incoming κ (a ∘ x n) (grid P Q (x n) (weight μ (label n))).P) b i)
        atTop (𝓝 (∫ y, rightFn κ P Z a i b y ∂μ)) := by
    exact (right_moment m z v ca i b).congr' (Eventually.of_forall fun n =>
      (right_eval (x n) (weight μ (label n)) κ P Q Z i b a).symm)
  have l₁ (i b) : Tendsto (fun n => trialPlus (u n) i b) atTop (𝓝 (lpos κ Q μ Y i b)) :=
    (L i b id continuous_id).const_add ((1 : Matrix C C ℂ) i b)
  have l₂ (i b) : Tendsto (fun n => trialMinus (u n) i b) atTop (𝓝 (lneg κ Q μ Y i b)) :=
    (L i b Neg.neg continuous_neg).neg
  have r₁ (i b) : Tendsto (fun n => dualMinus (u n) b i) atTop (𝓝 (rneg κ P μ Z i b)) :=
    (R i b id continuous_id).const_add ((1 : Matrix C C ℂ) b i)
  have r₂ (i b) : Tendsto (fun n => dualPlus (u n) b i) atTop (𝓝 (rpos κ P μ Z i b)) :=
    (R i b Neg.neg continuous_neg).neg
  refine consistent u ⟨t,?_,?_,?_,?_⟩
  · intro b i
    rw [cut.left]
    exact (l₁ i b).add (l₂ i b)
  · intro b i
    rw [cut.leftD]
    exact ((l₁ i b).sub (l₂ i b)).const_mul (κ i)
  · intro b i
    rw [cut.right]
    exact ((r₁ i b).add (r₂ i b)).const_mul (κ b / κ i)
  · intro b i
    rw [cut.rightD]
    exact ((r₂ i b).sub (r₁ i b)).const_mul (κ b)

end Toda.Green
