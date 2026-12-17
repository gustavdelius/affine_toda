module

public import TodaContinuum.GreenRead
public import TodaContinuum.GreenExist

/-! Reconstruct the source terms by summing over components. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Complex Set MeasureTheory Filter Topology Toda.Wronskian
variable {A : ℝ} {C : Type*} [DecidableEq C] {κ : C → ℂ} {P Y Z : C → ℝ → ℂ}

open Toda.Pais
variable [Fintype C]

omit [DecidableEq C] in
theorem wl_sum (κ : C → ℂ) (P Y : C → ℝ → ℂ) (b : C) (t s : ℝ) :
    ∑ i, P i t * wl κ P Y i b t s = -(lowerK κ P P t s * Y b s) := by
  by_cases e : s < t
  · simp only [lowerK,wl,ite_eq_left e,sub_mul,← Finset.sum_neg_distrib,Finset.sum_mul,← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    rw [green,abs_of_nonneg (sub_nonneg.mpr e.le),ofReal_sub,mul_sub (-κ i),exp_sub]
    simp [out,inc,exp_neg,div_eq_mul_inv]
    ring
  · simp [wl,e,triangle κ P P (not_lt.mp e)]

omit [DecidableEq C] in
theorem er_sum (κ : C → ℂ) (P Z : C → ℝ → ℂ) (b : C) (t s : ℝ) :
    ∑ i, 1/(2*κ i) * P i t * er κ P Z i b t s = -(Z b s * lowerK κ P P s t) := by
  by_cases e : s < t
  · simp [er,e,triangle κ P P e.le]
  · simp only [lowerK,er,ite_eq_right e,mul_sub,← Finset.sum_neg_distrib,Finset.mul_sum,← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    rw [green,abs_of_nonneg (sub_nonneg.mpr (not_lt.mp e)),ofReal_sub,mul_sub,exp_sub]
    simp [out,inc,exp_neg,div_eq_mul_inv]
    ring

theorem west_col (p : Bump A P) (v : Volterra κ P P (box A) A Y Z)
    (b : C) {t : ℝ} (ht : t ∈ Icc (-A) A) :
    ∑ i, P i t * (westWave A κ P Y b).f i t = Y b t := by
  have cp := p.c
  have y := v.y
  have h (i) : Integrable (wl κ P Y i b t) (box A) :=
    front_int A t (f := fun s => exp (κ i*t) * (out κ P i s s * Y b s) -
      exp (-κ i*t) * (out κ P i s (-s) * Y b s)) (by unfold out; fun_prop)
  simp_rw [west_read κ p y,mul_add,← integral_const_mul]
  rw [Finset.sum_add_distrib,← integral_finsetSum _
    (fun i _ => (h i).const_mul (P i t))]
  simp_rw [wl_sum,integral_neg]
  have w := v.left b t ht
  rw [inc] at w
  simp [Matrix.one_apply,mul_ite]
  linear_combination -w

theorem east_col (p : Bump A P) (v : Volterra κ P P (box A) A Y Z)
    (k : ∀ i, κ i ≠ 0) (b : C) {t : ℝ} (ht : t ∈ Icc (-A) A) :
    ∑ i, P i t * (eastWave A κ P Z b).f i t = 2 * κ b * Z b t := by
  have cp := p.c
  have z := v.z
  have h (i) : Integrable (er κ P Z i b t) (box A) :=
    back_int A t (f := fun s => exp (-κ i*t) * (Z b s * inc κ P i s s) -
      exp (κ i*t) * (Z b s * inc κ P i s (-s))) (by unfold inc; fun_prop)
  have w : ∑ i, 1/(2*κ i) * P i t * beam (-κ i) (rm A κ P Z i b) (rp A κ P Z i b) t =
      Z b t := by
    simp_rw [east_read κ p z,mul_add,← integral_const_mul]
    rw [Finset.sum_add_distrib,← integral_finsetSum _
      (fun i _ => (h i).const_mul (1/(2*κ i)*P i t))]
    simp_rw [er_sum,integral_neg]
    have u := v.right b t ht
    rw [out,neg_mul] at u
    simp [Matrix.one_apply,mul_ite]
    linear_combination -u
  rw [← w, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  simp only [eastWave]
  field_simp [k i]

end Toda.Green
