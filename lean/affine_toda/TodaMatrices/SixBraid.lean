module

public import TodaMatrices.Six

@[expose] public section
noncomputable section
namespace Toda.Six

abbrev Triple := Bool × Bool × Bool

def leg12 (A : Matrix Pair Pair ℂ) : Matrix Triple Triple ℂ :=
  Matrix.of fun i j => if i.2.2 = j.2.2 then A (i.1,i.2.1) (j.1,j.2.1) else 0

def leg23 (A : Matrix Pair Pair ℂ) : Matrix Triple Triple ℂ :=
  Matrix.of fun i j => if i.1 = j.1 then A i.2 j.2 else 0

private theorem left_mul (A : Matrix Pair Pair ℂ) (M : Matrix Triple Triple ℂ) (i j : Triple) :
    (leg12 A * M) i j = ∑ a : Bool, ∑ b : Bool, A (i.1,i.2.1) (a,b) * M (a,b,i.2.2) j := by
  simp [Matrix.mul_apply, leg12, Fintype.sum_prod_type, ite_mul]

private theorem right_mul (A : Matrix Pair Pair ℂ) (M : Matrix Triple Triple ℂ) (i j : Triple) :
    (leg23 A * M) i j = ∑ a : Bool, ∑ b : Bool, A i.2 (a,b) * M (i.1,a,b) j := by
  rw [Matrix.mul_apply, Fintype.sum_prod_type_right]
  simp [leg23, ite_mul, Fintype.sum_prod_type]

/-- Every nonzero matrix entry preserves total spin. -/
theorem ice_rule (q z : ℂ) (i j : Pair) (h : checkR q z i j ≠ 0) :
    i.1.toNat + i.2.toNat = j.1.toNat + j.2.toNat := by
  obtain ⟨a,b⟩ := i
  obtain ⟨c,d⟩ := j
  cases a <;> cases b <;> cases c <;> cases d <;> simp [checkR, weight] at h ⊢

set_option maxHeartbeats 8000000 in
/-- eq-ybe-braid with u = x₁/x₂ and v = x₂/x₃. Expanding the spectator
deltas first reduces each matrix element to finite two-state sums. -/
theorem ybe_braid {q u v : ℂ} (hu : q^2 ≠ u) (hv : q^2 ≠ v) (huv : q^2 ≠ u*v) :
    leg12 (checkR q v) * leg23 (checkR q (u*v)) * leg12 (checkR q u) =
    leg23 (checkR q u) * leg12 (checkR q (u*v)) * leg23 (checkR q v) := by
  have du := sub_ne_zero.mpr hu
  have dv := sub_ne_zero.mpr hv
  have duv := sub_ne_zero.mpr huv
  apply Matrix.ext
  rintro ⟨a,b,c⟩ ⟨d,e,f⟩
  simp only [Matrix.mul_assoc, left_mul, right_mul]
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;>
    simp [leg12, leg23, checkR, weight]
  all_goals generalize et : q^2 - u*v = t at duv ⊢
  all_goals field_simp
  all_goals subst t
  all_goals ring

end Toda.Six
