module

public import TodaResolvent.PaisLimit

/-! A Nyström grid for V₂ R₀ V₁. Index i represents a quadrature point
and a coordinate in the intermediate fiber. The two factors need neither
commute nor coincide. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Complex Matrix

variable {C F : Type*} [Fintype C] (κ : C → ℂ)
    (V₁ : ℝ → Matrix C F ℂ) (V₂ : ℝ → Matrix F C ℂ)
    {n : ℕ} (x : Fin n → ℝ) (b : Fin n → F) (w : Fin n → ℂ)

def nystrom : Grid C where
  n := n
  x := x
  P := Matrix.of fun i c => V₂ (x i) (b i) c
  Q := Matrix.of fun c j => V₁ (x j) c (b j) * w j

def birman [DecidableEq C] (s t : ℝ) : Matrix F F ℂ :=
  V₂ s * diagonal (fun c => green (κ c) s t) * V₁ t

theorem sampled_kernel [DecidableEq C] :
    let a := nystrom V₁ V₂ x b w
    kernel κ a.x a.P a.Q = Matrix.of (fun i j =>
      birman κ V₁ V₂ (x i) (x j) (b i) (b j) * w j) := by
  ext i j
  simp only [kernel, nystrom, birman, of_apply, Matrix.mul_apply, Finset.sum_mul]
  simp [Matrix.diagonal_apply, mul_ite, mul_assoc]
  rfl

omit [Fintype C] in
theorem free_split (k : ℂ) (s t : ℝ) (h : t ≤ s) :
    green k s t - exp (k*s) * (exp (-k*t) / (2*k)) =
      -(sinh (k * ((s:ℂ)-t)) / k) := by
  rw [green, abs_of_nonneg (sub_nonneg.mpr h), ofReal_sub, ← mul_div_assoc, ← exp_add,
    show k*s + -k*t = k * ((s:ℂ)-t) by ring, neg_mul k ((s:ℂ)-t),
    sinh]
  simp only [div_eq_mul_inv,_root_.mul_inv_rev]
  ring

variable {I : Type*}

theorem volterra_entry (x : I → ℝ) (P : Matrix I C ℂ) (Q : Matrix C I ℂ)
    (i j : I) (h : x j ≤ x i) :
    lower κ x P Q i j = -(∑ c, P i c *
      (sinh (κ c * ((x i:ℂ)-x j)) / κ c) * Q c j) := by
  rw [lower, Matrix.sub_apply, kernel, of_apply, Matrix.mul_apply, ← Finset.sum_sub_distrib,
    ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [incoming, outgoing, of_apply, of_apply]
  have e := free_split (κ c) _ _ h
  linear_combination P i c * Q c j * e

theorem recurrence [Fintype I] [DecidableEq I]
    (x : I → ℝ) (P : Matrix I C ℂ) (Q : Matrix C I ℂ) (i : I) (a : C) :
    solve κ x P Q i a = P i a * exp (κ a * x i) +
      ∑ j with x j < x i, (∑ c, P i c *
        (sinh (κ c * ((x i:ℂ)-x j)) / κ c) * Q c j) * solve κ x P Q j a := by
  have es := solve_eq κ x P Q
  rw [Matrix.add_mul, Matrix.one_mul] at es
  have e : solve κ x P Q i a + (lower κ x P Q * solve κ x P Q) i a =
      P i a * exp (κ a * x i) := congrArg (fun B : Matrix I C ℂ => B i a) es
  rw [Matrix.mul_apply] at e
  rw [eq_sub_of_add_eq e, sub_eq_add_neg, ← Finset.sum_neg_distrib, Finset.sum_filter]
  congr 1
  refine Finset.sum_congr rfl fun j _ => ?_
  split
  · next h => rw [volterra_entry _ _ _ _ _ _ h.le,neg_mul,neg_neg]
  · next h => rw [strict _ _ _ _ _ _ (not_lt.mp h),zero_mul,neg_zero]

end Toda.Pais
