module

public import TodaContinuum.GreenResidual
public import TodaContinuum.GreenScale

/-! Plug the continuous column factors into the mesh equations. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}
variable {C : Type*} [Fintype C] {κ : C → ℂ} {P Q Y Z : C → ℝ → ℂ}

open Matrix
def refL (Y : C → ℝ → ℂ) {n : ℕ} (s : Fin n → ℝ) := Matrix.of (fun i b => Y b (s i))
def refR (Z : C → ℝ → ℂ) {n : ℕ} (s w : Fin n → ℝ) :=
  Matrix.of (fun b i => Z b (s i) * (w i : ℂ))

def trial (m : Mesh μ A x label) (v : Volterra κ P Q μ A Y Z)
    {B : ℝ} (c : Bounds κ P Q A B)
    {ε : ℕ → ℝ} (p : ∀ n, 0 ≤ ε n)
    (l : ∀ b, errs μ x label A ε (fun t s => lowerK κ P Q t s * Y b s))
    (r : ∀ b, errs μ x label A ε (fun t s => Z b s * lowerK κ P Q s t)) (n : ℕ) :
    Trial κ (grid P Q (x n) (weight μ (label n))) (budget μ B) (ε n) where
  Y := refL Y (x n)
  Z := refR Z (x n) (weight μ (label n))
  p := fun _ => B
  q := weight μ (label n)
  pe := fun _ => zero_le_one.trans c.one
  qe := weight_nn μ (label n)
  small := p n
  bound := budget_bound (m.meas n) c.one
  scale := by
    intro i j
    change ‖lower κ (x n) _ _ i j‖ ≤ _
    rw [lower_eq,norm_mul,Complex.norm_real, Real.norm_of_nonneg (weight_nn μ (label n) j)]
    exact mul_le_mul_of_nonneg_right (c.lower _ (m.inside n i) _ (m.inside n j)) (weight_nn _ _ _)
  errL := by
    intro i b
    let g := grid P Q (x n) (weight μ (label n))
    change ‖((1+lower κ (x n) g.P g.Q)*refL Y (x n) - incoming κ (x n) g.P :
      Matrix (Fin (N n)) C ℂ) i b‖ ≤ _
    rw [Matrix.add_mul,Matrix.one_mul,Matrix.sub_apply,Matrix.add_apply,Matrix.mul_apply]
    have t := v.left b (x n i) (m.inside n i)
    change ‖Y b (x n i) + _ - inc κ P b (x n i) (x n i)‖ ≤ _
    rw [← t,add_sub_add_left_eq_sub]
    have eq : ∀ j, lower κ (x n) g.P g.Q i j * refL Y (x n) j b =
        (weight μ (label n) j : ℂ) * (lowerK κ P Q (x n i) (x n j) * Y b (x n j)) := by
      intro j
      unfold g
      rw [lower_eq,refL,Matrix.of_apply]
      ring
    rw [Finset.sum_congr rfl (fun j _ => eq j)]
    have h := l b n _ (m.inside n i)
    exact h.trans (le_mul_of_one_le_left (p n) c.one)
  errR := by
    intro b i
    let w := weight μ (label n)
    let g := grid P Q (x n) w
    change ‖(refR Z (x n) w * (1+lower κ (x n) g.P g.Q) - outgoing κ (x n) g.Q :
      Matrix C (Fin (N n)) ℂ) b i‖ ≤ _
    rw [Matrix.mul_add,Matrix.mul_one,Matrix.sub_apply,Matrix.add_apply,Matrix.mul_apply,out_eq]
    have t := v.right b (x n i) (m.inside n i)
    rw [← t]
    have h := r b n _ (m.inside n i)
    have eq : ∀ j, refR Z (x n) w b j * lower κ (x n) (grid P Q (x n) w).P
          (grid P Q (x n) w).Q j i =
        (w j * (Z b (x n j) * lowerK κ P Q (x n j) (x n i))) * (w i : ℂ) := by
      intro j
      rw [lower_eq,refR,Matrix.of_apply]
      ring
    rw [Finset.sum_congr rfl (fun j _ => eq j)]
    rw [← Finset.sum_mul,refR,of_apply,← add_mul,← sub_mul,add_sub_add_left_eq_sub,
      norm_mul,Complex.norm_real,Real.norm_of_nonneg (weight_nn μ (label n) i),mul_comm]
    exact mul_le_mul_of_nonneg_left h (weight_nn μ (label n) i)
  readL := left_sum (x n) (m.meas n) c (m.inside n)
  readR := right_sum (x n) (m.meas n) c (m.inside n)

end Toda.Green
