module

public import TodaFluctuation.JostBasis

/-! A limiting matrix given by an eigenbasis need not already be diagonal
in the supplied field coordinates. Transfer the incoming dimension bound
using exponential convergence of each matrix entry. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Filter Topology Complex Toda.Domain Toda.Spectrum Toda.Control

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ}
    {V₀ : ι → ι → ℂ} {k : ι → ℂ} {e : ι → ι → ℂ}

theorem exponential_bound {d : ℝ} (hd : 0 < d)
    (h : ∀ i j, ∃ c : ℂ, Tendsto (fun x : ℝ =>
      remainder V z k x i j / exp ((d:ℂ)*x)) atBot (𝓝 c)) : Exponential V z k := by
  choose c hc using h
  let C := ∑ i, ∑ j, ‖c i j‖
  let R (x : ℝ) (i : ι) := ∑ j, ‖remainder V z k x i j / exp ((d:ℂ)*x)‖
  have t : Tendsto (fun x => ∑ i, R x i) atBot (𝓝 C) :=
    tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (hc i j).norm
  have hn : 0 ≤ C := Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => norm_nonneg _
  refine ⟨C+1,d,add_nonneg hn zero_le_one,hd,?_⟩
  filter_upwards [t.eventually (gt_mem_nhds (lt_add_one C))] with x hx
  intro i
  have le : R x i ≤ C+1 :=
    (Finset.single_le_sum (f := R x) (fun _ _ => Finset.sum_nonneg fun _ _ => norm_nonneg _)
      (Finset.mem_univ i)).trans hx.le
  simp only [R,norm_div,norm_exp,mul_re,ofReal_re,ofReal_im,mul_zero,sub_zero,
    ← Finset.sum_div] at le
  exact (div_le_iff₀ (Real.exp_pos _)).mp le

theorem left_bound (pV : Potential V) (hk : ∀ i, 0 ≤ (k i).re)
    (he : LinearIndependent ℂ e)
    (eig : ∀ i, (Matrix.of V₀).mulVec (e i) = (z + k i ^ 2) • e i)
    (tail : ∃ d : ℝ, 0 < d ∧ ∀ i j, ∃ c : ℂ,
      Tendsto (fun x : ℝ => (V x i j - V₀ i j) / exp ((d:ℂ)*x)) atBot (𝓝 c)) :
    LeftBound V z (Fintype.card (Closed k)) := by
  classical
  let P : Matrix ι ι ℂ := Matrix.of fun i j => e j i
  let Q := P⁻¹
  have unit : IsUnit P.det := (Matrix.isUnit_iff_isUnit_det P).mp
    (Matrix.linearIndependent_col_iff_isUnit.mp (show LinearIndependent ℂ P.col from he))
  have l : Q * P = 1 := Matrix.nonsing_inv_mul P unit
  have r : P * Q = 1 := Matrix.mul_nonsing_inv P unit
  let D := Matrix.diagonal (fun i => z + k i ^ 2)
  have eq : Matrix.of V₀ * P = P * D := by
    ext i j
    unfold D
    rw [Matrix.mul_diagonal]
    exact (congrFun (eig j) i).trans (mul_comm _ _)
  have diag : Q * Matrix.of V₀ * P = D := by
    rw [Matrix.mul_assoc,eq,← Matrix.mul_assoc,l,Matrix.one_mul]
  refine coords_bound r (incoming_bound (conjugate_potential Q P pV) ?_ hk)
  obtain ⟨d,hd,h⟩ := tail
  refine exponential_bound hd ?_
  intro i j
  let A (x : ℝ) (m n : ι) := (V x m n - V₀ m n) / exp ((d:ℂ)*x)
  obtain ⟨c,hc⟩ := conjugate_limit Q P (V := A) h i j
  refine ⟨c,hc.congr' (Eventually.of_forall fun x => ?_)⟩
  have a : Matrix.of (A x) =
      (exp ((d:ℂ)*x))⁻¹ • (Matrix.of (V x) - Matrix.of V₀) := by
    ext m n
    simp [A,div_eq_mul_inv,mul_comm]
  rw [conjugate,a,Matrix.mul_smul,Matrix.smul_mul,Matrix.mul_sub,Matrix.sub_mul,
    diag,Matrix.smul_apply,Matrix.sub_apply]
  simp only [D,Matrix.diagonal_apply,remainder,conjugate,smul_eq_mul,div_eq_mul_inv,mul_comm]

end Toda.Jost
