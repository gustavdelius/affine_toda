import SineRates
open Real Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ} {q x : ℝ}

theorem geometric_factor (hq : q < 1) (hx : 0 ≤ x) (hl : x ≤ q) :
    (1-x)⁻¹ ≤ exp (x / (1-q)) := by
  have hx' := sub_pos.mpr (hl.trans_lt hq)
  apply (log_le_iff_le_exp (inv_pos.mpr hx')).mp
  have h := log_le_sub_one_of_pos (inv_pos.mpr hx')
  refine h.trans ?_
  rw [show (1-x)⁻¹ - 1 = x / (1-x) by field_simp; ring]
  exact div_le_div_of_nonneg_left hx (sub_pos.mpr hq) (by linarith)

theorem geometric_cost (hq : 0 < q) (hu : q < 1) (W : ℕ) :
    ∑ j : Fin (W+1), q^(j.val+1) / (1-q) ≤ q / (1-q)^2 := by
  have ht := (hasSum_geometric_of_lt_one hq.le hu).mul_right q
  simp_rw [pow_succ]
  rw [← Finset.sum_div,Fin.sum_univ_eq_sum_range (fun n => q^n*q)]
  have hp : 0 < 1-q := sub_pos.mpr hu
  refine (div_le_div_of_nonneg_right
    (ht.summable.sum_le_tsum _ (fun i _ => by positivity)) hp.le).trans_eq ?_
  rw [ht.tsum_eq]
  field_simp

theorem geometric_product {f : Fin (W+1) → ℝ} (hq : 0 < q) (hu : q < 1)
    (hf : ∀ j, 0 ≤ f j) (hb : ∀ j, f j ≤ q^(j.val+1)) :
    ∏ j, (1 - f j)⁻¹ ≤ exp (q / (1-q)^2) := by
  have hl (j : Fin (W+1)) : f j ≤ q :=
    (hb j).trans (pow_le_of_le_one hq.le hu.le (Nat.succ_ne_zero _))
  refine le_trans ?_ (exp_le_exp.mpr (geometric_cost hq hu W))
  rw [exp_sum]
  apply Finset.prod_le_prod₀ (fun j _ => (inv_pos.mpr (sub_pos.mpr ((hl j).trans_lt hu))).le)
  intro j _
  exact (geometric_factor hu (hf j) (hl j)).trans
    (exp_le_exp.mpr (div_le_div_of_nonneg_right (hb j) (sub_pos.mpr hu).le))

theorem rate_majorant {a L : ℝ} {k : ℕ} (ha : 0 < a) (hw : width W * a = L)
    (j : Fin (W+1)) :
    decay j ^ k ≤ exp (-(k*a/L)) ^ (j.val+1) := by
  rw [decay,← exp_nat_mul,← exp_nat_mul,exp_le_exp]
  have h := mul_le_mul_of_nonneg_left (scaled ha hw j).1 (Nat.cast_nonneg k (α := ℝ))
  unfold coord at h
  push_cast
  simp only [div_eq_mul_inv] at h ⊢
  linarith

end Toda.Cylinder.Sine
