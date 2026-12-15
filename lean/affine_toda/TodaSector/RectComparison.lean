module

public import TodaSector.Inverse
public import TodaSchatten.Trace
public import Mathlib.Tactic.Abel

/-! The trace ideal property propagates a trace-class resolvent
difference at one parameter to every common resolvent point. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open scoped ENNReal
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
  {A B : E →ₗ.[ℂ] E} {z w : ℂ} {M : ℝ}

theorem shift_pair (a : -z ∈ A.resolventSet) (a' : -w ∈ A.resolventSet) :
    R A z - R A w = (z-w) • (R A z * R A w) := by
  have h := LinearPMap.resolvent_sub_resolvent a a'
  rw [neg_sub_neg] at h
  exact h

theorem difference_factor (a : -z ∈ A.resolventSet) (b : -z ∈ B.resolventSet)
    (a' : -w ∈ A.resolventSet) (b' : -w ∈ B.resolventSet) :
    R A z - R B z = (1 + (z-w) • R A z) * (R A w - R B w) * (1 + (z-w) • R B z) := by
  have p : (1 + (z-w) • R A z) * R A w = R A z := by
    rw [add_mul,one_mul,smul_mul_assoc,← shift_pair a a']
    abel
  have q : R B w * (1 + (z-w) • R B z) = R B z := by
    have r := shift_pair b' b
    rw [← neg_sub z w,neg_smul] at r
    rw [mul_add,mul_one,mul_smul_comm,← neg_neg ((z-w) • (R B w * R B z)),← r]
    abel
  rw [mul_sub,p,sub_mul,mul_assoc (1 + _),q,mul_add,mul_one,mul_smul_comm,add_mul,one_mul,
    smul_mul_assoc]
  abel

theorem sandwich {X Y T : E →L[ℂ] E} (p : ‖X‖ ≤ M) (q : ‖Y‖ ≤ M)
    (h : T.nuclearENorm ≠ ⊤) :
    (X * T * Y).nuclearENorm ≠ ⊤ ∧
      (X * T * Y).nuclearENorm.toReal ≤ M^2 * T.nuclearENorm.toReal := by
  have e : (X*T*Y).nuclearENorm ≤ ‖X‖ₑ * T.nuclearENorm * ‖Y‖ₑ :=
    X.nuclearENorm_comp_comp_le T Y
  have f : ‖X‖ₑ * T.nuclearENorm * ‖Y‖ₑ ≠ ⊤ :=
    ENNReal.mul_ne_top (ENNReal.mul_ne_top eNorm_ne_top h) eNorm_ne_top
  refine ⟨(e.trans_lt f.lt_top).ne, (ENNReal.toReal_mono f e).trans ?_⟩
  rw [ENNReal.toReal_mul,ENNReal.toReal_mul,toReal_eNorm,toReal_eNorm,mul_right_comm,sq]
  exact mul_le_mul_of_nonneg_right
    (mul_le_mul p q (norm_nonneg _) ((norm_nonneg _).trans p)) ENNReal.toReal_nonneg

theorem factor_norm {X : E →L[ℂ] E} (p : ‖X‖ ≤ M) (s : ℂ) :
    ‖1 + s • X‖ ≤ 1 + ‖s‖ * M := by
  refine (norm_add_le _ _).trans (add_le_add (show ‖(1 : E →L[ℂ] E)‖ ≤ 1 from ContinuousLinearMap.norm_id_le) ?_)
  rw [norm_smul]
  exact mul_le_mul_of_nonneg_left p (norm_nonneg _)

theorem comparison (a : -z ∈ A.resolventSet) (b : -z ∈ B.resolventSet)
    (a' : -w ∈ A.resolventSet) (b' : -w ∈ B.resolventSet)
    (p : ‖R A z‖ ≤ M) (q : ‖R B z‖ ≤ M) (h : (R A w - R B w).nuclearENorm ≠ ⊤) :
    (R A z - R B z).nuclearENorm ≠ ⊤ ∧
      (R A z - R B z).nuclearENorm.toReal ≤ (1 + ‖z-w‖ * M)^2 * (R A w - R B w).nuclearENorm.toReal := by
  rw [difference_factor a b a' b']
  exact sandwich (factor_norm p _) (factor_norm q _) h

end Toda.Sector
