module

public import TodaContinuum.GreenBounds

/-! The kernel and the two cut readouts use one quadrature weight per site. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}
variable {C : Type*} [Fintype C]
variable {n : ℕ} (s : Fin n → ℝ) (w : Fin n → ℝ)

open Matrix
variable (κ : C → ℂ) (P Q : C → ℝ → ℂ)

theorem lower_eq (i j : Fin n) :
    lower κ s (grid P Q s w).P (grid P Q s w).Q i j =
      lowerK κ P Q (s i) (s j) * w j := by
  simp only [lower,lowerK,kernel,incoming,outgoing,inc,out,Matrix.sub_apply,of_apply,
    Matrix.mul_apply,sub_mul,Finset.sum_mul,mul_assoc]

omit [Fintype C] in
theorem out_eq (r : Fin n → ℝ) (b : C) (i : Fin n) :
    outgoing κ r (grid P Q s w).Q b i = out κ Q b (s i) (r i) * w i := by
  simp only [outgoing,out,of_apply,mul_assoc]

variable {κ P Q} {B : ℝ} {l : ℝ → Fin n} (hl : Measurable l)
  (bd : Bounds κ P Q A B) (hs : ∀ i, s i ∈ Set.Icc (-A) A)

theorem flip_mem {r : Fin n → ℝ} (hr : r ∈ ({s,-s} : Set (Fin n → ℝ)))
    (hs : ∀ i, s i ∈ Set.Icc (-A) A) (i : Fin n) : r i ∈ Set.Icc (-A) A := by
  rcases hr with e | e
  · rw [e]; exact hs i
  · change r = -s at e
    rw [e,Pi.neg_apply]
    exact ⟨neg_le_neg (hs i).2,neg_le.mp (hs i).1⟩

include hl bd hs in
theorem left_sum (r : Fin n → ℝ) (hr : r ∈ ({s,-s} : Set (Fin n → ℝ))) (b : C) :
    ∑ i, ‖(outgoing κ r (grid P Q s (weight μ l)).Q * west s) b i‖ * B ≤ budget μ B := by
  refine read_sum hl _ fun i => ?_
  rw [west,mul_diagonal,out_eq]
  have v := bd.outB b _ (hs i) _ (flip_mem s hr hs i)
  have t := zero_le_one.trans bd.one
  split
  · rw [mul_one,norm_mul,Complex.norm_real,Real.norm_of_nonneg (weight_nn μ l i)]
    exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right v (weight_nn _ _ _)) t
  · rw [mul_zero,norm_zero,zero_mul]
    exact mul_nonneg (mul_nonneg t (weight_nn _ _ _)) t

include hl bd hs in
theorem right_sum (r : Fin n → ℝ) (hr : r ∈ ({s,-s} : Set (Fin n → ℝ))) (b : C) :
    ∑ i, ‖(east s * incoming κ r (grid P Q s (weight μ l)).P) i b‖ * weight μ l i ≤
      budget μ B := by
  refine read_sum hl _ fun i => ?_
  rw [east,diagonal_mul]
  have v := bd.incB b _ (hs i) _ (flip_mem s hr hs i)
  have t := zero_le_one.trans bd.one
  refine le_trans ?_ (le_mul_of_one_le_right (mul_nonneg t (weight_nn μ l i)) bd.one)
  apply mul_le_mul_of_nonneg_right _ (weight_nn _ _ _)
  split
  · rw [zero_mul,norm_zero]; exact t
  · rw [one_mul]; exact v

end Toda.Green
