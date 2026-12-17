import RowPowers
open Filter Topology MeasureTheory Real Toda.Transfer Toda.OS Toda.NN Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩

variable {L : ℝ} {W V : ℕ} {R : Type} [Fintype R]

def energyN (n : Index W R → ℕ) : ℝ := ∑ j, (n j:ℝ) * coord j.1

theorem energy_widen (h : W ≤ V) (n : Index W R → ℕ) :
    energyN (pad (widen h R) n) = energyN n := by
  apply exp_injective
  rw [energyN,energyN,exp_sum,exp_sum,pad_prod (widen h R) n
    (fun j k => exp ((k:ℝ)*coord j.1)) (by simp)]
  rfl

theorem energy_nonneg (n : Index W R → ℕ) : 0 ≤ energyN n :=
  Finset.sum_nonneg fun j _ => mul_nonneg (Nat.cast_nonneg _) (coord_pos j.1).le

theorem occupation_bounds (m : Mesh 1 L) (n : Index m.W R → ℕ) :
    exp (-(m.a * (π / L * energyN n))) ≤ value r n ∧
    value r n ≤ exp (-(m.a * (energyN n / L))) := by
  have he : value r n = exp (-(∑ j, (n j:ℝ) * rate j.1)) := by
    rw [← Finset.sum_neg_distrib,exp_sum,value]
    refine Finset.prod_congr rfl fun j _ => ?_
    rw [r,decay,← exp_nat_mul,mul_neg]
  rw [he,exp_le_exp,exp_le_exp,neg_le_neg_iff,neg_le_neg_iff,energyN,
    Finset.mul_sum,Finset.mul_sum,Finset.sum_div,Finset.mul_sum]
  constructor
  · refine Finset.sum_le_sum fun j _ => ?_
    refine (mul_le_mul_of_nonneg_left (scaled m.pos m.space j.1).2 (Nat.cast_nonneg (n j))).trans_eq ?_
    ring
  · refine Finset.sum_le_sum fun j _ => ?_
    refine le_trans (le_of_eq ?_) (mul_le_mul_of_nonneg_left
      (scaled m.pos m.space j.1).1 (Nat.cast_nonneg (n j)))
    ring

variable [DecidableEq R]

theorem damping (m : Mesh 1 L) (n : Index m.W R → ℕ) (k : ℕ) :
    exp (-(k*m.a * (cost 1 L R + π/L * energyN n))) ≤ factor m n ^ k ∧
    factor m n ^ k ≤ exp (-(k*m.a * (energyN n / L))) := by
  obtain ⟨hl,hu⟩ := occupation_bounds m n
  have h1 := mul_le_mul (base_bounds m R).1 hl (exp_pos _).le (norm_nonneg _)
  rw [← exp_add] at h1
  constructor
  · refine le_trans (le_of_eq ?_) (pow_le_pow_left₀ (exp_pos _).le h1 k)
    rw [← exp_nat_mul]; congr 1; ring
  · refine (pow_le_pow_left₀ (factor_pos m n).le ((factor_le m n).trans hu) k).trans_eq ?_
    rw [← exp_nat_mul]; congr 1; ring

theorem lifted_coord (m : Mesh 1 L) (k : ℕ) (h : W ≤ m.W)
    (x : States W R) (i : Labels R) :
    ∃ t : ℝ, 0 ≤ t ∧ t ≤ 1 ∧
      ((lift m R ^ k) (inj W R x)).val i = (t:ℂ) * (inj W R x).val i ∧
      ∀ n, i = tag W R n →
        exp (-(k*m.a * (cost 1 L R + π/L * energyN n))) ≤ t := by
  obtain ⟨y,hy⟩ := level_mono (R := R) h (show (model W R).embed x ∈ level W R from ⟨x,rfl⟩)
  have hh : inj W R x = inj m.W R y := Subtype.ext hy.symm
  rw [hh,lift_action]
  by_cases hi : i ∈ Set.range (tag m.W R)
  · obtain ⟨j,rfl⟩ := hi
    refine ⟨factor m j ^ k,pow_nonneg (factor_pos m j).le _,
      pow_le_one₀ (factor_pos m j).le ((factor_le m j).trans (weight_le j)),
      reference_power m y k j,fun n hn => ?_⟩
    have hj := (tag m.W R).injective (hn.trans (tag_widen h n).symm)
    subst j
    simpa only [energy_widen] using (damping m (pad (widen h R) n) k).1
  · refine ⟨1,zero_le_one,le_rfl,?_,fun n hn => False.elim (hi
      ⟨_,(tag_widen h n).trans hn.symm⟩)⟩
    change (model m.W R).embed _ i = _ * (model m.W R).embed _ i
    rw [Model.outside _ hi,Model.outside _ hi,mul_zero]

end Toda.Cylinder.Sine
