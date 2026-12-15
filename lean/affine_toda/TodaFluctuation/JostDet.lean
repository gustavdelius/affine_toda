module

public import TodaSpectral.Wronskian
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.LinearAlgebra.LinearIndependent.Defs

/-! Wronskian matrices, bilinear change of basis, and the free determinant
with channels normalized using charge conjugation. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Toda.Wronskian

variable {C ι : Type*} [Fintype C] [Fintype ι] {V : Potential ι} {z : ℂ}
  {u v : Wave ι} {f g U F : C → Wave ι}

def table (f g : C → Wave ι) (x : ℝ) : Matrix C C ℂ :=
  Matrix.of fun b c => W (f b) (g c) x

theorem wronskian_sum (hu : Solves V z u) (hf : ∀ c, Solves V z (f c))
    (a : C → ℂ) (e : u.f = ∑ c, a c • (f c).f) (v : Wave ι) (x : ℝ) :
    W u v x = ∑ c, a c * W (f c) v x := by
  have eq (i : ι) : u.f i = fun y => ∑ c, a c * (f c).f i y := by
    funext y
    simp only [e, Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
  have d (i : ι) : u.d i x = ∑ c, a c * (f c).d i x := by
    have p := hu.first i x
    rw [eq] at p
    exact p.unique (HasDerivAt.fun_sum (u := Finset.univ)
      (fun c _ => ((hf c).first i x).const_mul (a c)))
  simp only [W,eq,d,Finset.sum_mul,Finset.mul_sum,← Finset.sum_sub_distrib]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun i _ => by ring

theorem skew (u v : Wave ι) (x : ℝ) : W u v x = - W v u x := by
  rw [W,W,← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

theorem change (hf : ∀ c, Solves V z (f c)) (hg : ∀ c, Solves V z (g c))
    (hu : ∀ c, Solves V z (U c)) (hv : ∀ c, Solves V z (F c))
    (A B : Matrix C C ℂ)
    (p : ∀ b, (U b).f = ∑ c, A b c • (f c).f)
    (q : ∀ b, (F b).f = ∑ c, B b c • (g c).f) (x : ℝ) :
    table U F x = A * table f g x * B.transpose := by
  ext b c
  simp only [Matrix.mul_apply,Matrix.transpose_apply,table,Matrix.of_apply]
  rw [skew, wronskian_sum (hv c) hg (B c) (q c), ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [skew, wronskian_sum (hu b) hf (A b) (p b), mul_neg, neg_neg, mul_comm]

variable [DecidableEq C] {κ : C → ℂ} {bar : Equiv.Perm C} {e : C → ι → ℂ}

def Charge (e : C → ι → ℂ) (bar : Equiv.Perm C) : Prop :=
  ∀ b c, ∑ i, e b i * e c i = if bar b = c then 1 else 0

theorem independent (h : Charge e bar) : LinearIndependent ℂ e := by
  unfold Charge at h
  apply Fintype.linearIndependent_iff.mpr
  intro a ha b
  calc
    a b = ∑ c, a c * (∑ i, e c i * e (bar b) i) := by simp [h]
    _ = ∑ i, (∑ c, a c • e c) i * e (bar b) i := by
      simp only [Finset.sum_apply,Pi.smul_apply,smul_eq_mul,Finset.sum_mul,Finset.mul_sum,mul_assoc]
      rw [Finset.sum_comm]
    _ = 0 := by rw [ha]; simp

def free (κ : C → ℂ) (bar : Equiv.Perm C) : Matrix C C ℂ :=
  Matrix.of fun b c => -2 * κ b * if bar b = c then 1 else 0

theorem free_nonzero (hk : ∀ b, 0 < (κ b).re) (bar : Equiv.Perm C) : (free κ bar).det ≠ 0 := by
  have eq : (free κ bar).submatrix id bar = Matrix.diagonal (fun b => -2 * κ b) := by
    ext b c
    simp [free,Matrix.diagonal_apply]
  intro hz
  have t := congrArg Matrix.det eq
  rw [Matrix.det_permute', hz, mul_zero, Matrix.det_diagonal] at t
  apply (Finset.prod_ne_zero_iff.mpr ?_) t.symm
  intro i _
  refine mul_ne_zero (by norm_num) ?_
  intro hn
  exact (hk i).ne (by rw [hn, Complex.zero_re])

end Toda.Jost
