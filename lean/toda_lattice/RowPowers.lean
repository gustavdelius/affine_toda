import FreeHeat
import CommonRows
open Filter Topology MeasureTheory Real Toda.Transfer Toda.OS Toda.NN Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩

variable {L : ℝ} {R : Type} [Fintype R] [DecidableEq R]

theorem base_bounds (m : Mesh 1 L) (R : Type) [Fintype R] [DecidableEq R] :
    exp (-(m.a * cost 1 L R)) ≤ ‖reference m R‖ ∧ ‖reference m R‖ ≤ 1 := by
  obtain ⟨hl,hu⟩ := share_bounds m R
  rw [← free_share_norm] at hl hu
  constructor
  · apply (pow_le_pow_iff_left₀ (exp_pos _).le (norm_nonneg _) (Nat.succ_ne_zero m.T)).mp
    rw [← exp_nat_mul,Nat.cast_succ,mul_neg,← mul_assoc,m.time,one_mul]
    exact hl
  · apply (pow_le_pow_iff_left₀ (norm_nonneg _) zero_le_one (Nat.succ_ne_zero m.T)).mp
    rw [one_pow]
    exact hu

def factor (m : Mesh 1 L) (n : Index m.W R → ℕ) := ‖reference m R‖ * value r n

theorem factor_pos (m : Mesh 1 L) (n : Index m.W R → ℕ) : 0 < factor m n :=
  mul_pos ((exp_pos _).trans_le (base_bounds m R).1) (weight_pos _)

theorem factor_le (m : Mesh 1 L) (n : Index m.W R → ℕ) : factor m n ≤ value r n :=
  mul_le_of_le_one_left (weight_pos n).le (base_bounds m R).2

theorem step_diagonal (m : Mesh 1 L) (x : States m.W R) (n : Index m.W R → ℕ) :
    (model m.W R).embed (reference m R x) (tag m.W R n) =
      (factor m n:ℂ) * (model m.W R).embed x (tag m.W R n) := by
  let b := model m.W R
  have hf : 0 < freeScale m R :=
    rpow_pos_of_pos (one_div_pos.mpr (freeTrace_spec m R).1) _
  have he : ‖reference m R‖ = freeScale m R * b.ρ := by
    rw [reference,norm_smul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hf,← b.norm_eq]
    rfl
  rw [factor,he,reference,smul_apply,map_smul]
  change (freeScale m R:ℂ) * b.embed (K m.W R x) (tag m.W R n) = _
  rw [b.diagonal,← mul_assoc,← Complex.ofReal_mul,← mul_assoc]

theorem reference_power (m : Mesh 1 L) (x : States m.W R) (k : ℕ)
    (n : Index m.W R → ℕ) :
    (model m.W R).embed ((reference m R ^ k) x) (tag m.W R n) =
      (↑(factor m n ^ k):ℂ) * (model m.W R).embed x (tag m.W R n) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ',mul_apply_eq_comp,step_diagonal,ih,pow_succ',Complex.ofReal_mul,mul_assoc]

def lift (m : Mesh 1 L) (R : Type) [Fintype R] [DecidableEq R] :=
  lifted (inj m.W R) (proj m.W R) (reference m R)

theorem lift_contraction (m : Mesh 1 L) (R : Type) [Fintype R] [DecidableEq R] (k : ℕ) :
    ‖lift m R ^ k‖ ≤ 1 := by
  have h : ‖lift m R‖ ≤ 1 :=
    (lifted_norm (inj_norm _ _) (proj_norm _ _) (reference m R)).trans (base_bounds m R).2
  exact (norm_pow_le _ k).trans (pow_le_one₀ (norm_nonneg _) h)

theorem lift_action (m : Mesh 1 L) (k : ℕ) (y : States m.W R) :
    (lift m R ^ k) (inj m.W R y) = inj m.W R ((reference m R ^ k) y) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ',pow_succ' (reference m R),mul_apply_eq_comp,ih]
    change inj m.W R (reference m R (proj m.W R (inj m.W R _))) = _
    rw [left]; rfl

end Toda.Cylinder.Sine
