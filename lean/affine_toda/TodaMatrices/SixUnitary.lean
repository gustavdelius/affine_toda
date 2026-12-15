module

public import TodaMatrices.Six

@[expose] public section
noncomputable section
namespace Toda.Six

variable {q z : ℂ}

/-- Braiding unitarity of the normalized rational matrix. -/
theorem r_unitarity (hz : z ≠ 0) (hd : q^2 ≠ z) (hi : z*q^2 ≠ 1) :
    checkR q z⁻¹ * checkR q z = 1 := by
  have d := sub_ne_zero.mpr hd
  have invz : q^2 - z⁻¹ = (z*q^2-1)/z := by field_simp
  have nz := sub_ne_zero.mpr hi
  apply Matrix.ext
  rintro ⟨a,b⟩ ⟨c,f⟩
  cases a <;> cases b <;> cases c <;> cases f <;>
    simp [Matrix.mul_apply, checkR, weight, Fintype.sum_prod_type]
  all_goals
    rw [invz]
    generalize et : z*q^2 - 1 = t at nz ⊢
    field_simp
  all_goals rw [← et]
  all_goals ring

/-- Chapter 7 to Part VI, with the same homogeneous ratio z. -/
theorem opposite (hq : q ≠ 0) (hz : z ≠ 0) (hi : z*q^2 ≠ 1) :
    flip * checkR q z⁻¹ * flip = checkR q⁻¹ z := by
  have invz : q^2 - z⁻¹ = (z*q^2-1)/z := by field_simp
  have nz := sub_ne_zero.mpr hi
  have invq : (q⁻¹)^2 - z = (1-z*q^2)/q^2 := by field_simp
  have neg : 1-z*q^2 = -(z*q^2-1) := by ring
  apply Matrix.ext
  rintro ⟨a,b⟩ ⟨c,f⟩
  rw [flip_right, flip_left]
  cases a <;> cases b <;> cases c <;> cases f <;>
    simp only [checkR, Matrix.of_apply, weight, Prod.swap]
  all_goals
    rw [invz, invq, neg]
    generalize et : z*q^2 - 1 = t at nz ⊢
    field_simp
  all_goals ring

/-- Parity on the first tensor factor. -/
def twist : Matrix Pair Pair ℂ := Matrix.diagonal (fun i => if i.1 then -1 else 1)

theorem twist_sq : twist * twist = 1 := by
  apply Matrix.ext
  rintro ⟨a,b⟩ ⟨c,d⟩
  cases a <;> cases b <;> cases c <;> cases d <;>
    simp [twist]

theorem sign_twist (q z : ℂ) : twist * checkR q z * twist = checkR (-q) z := by
  apply Matrix.ext
  rintro ⟨a,b⟩ ⟨c,d⟩
  unfold twist
  rw [Matrix.mul_diagonal, Matrix.diagonal_mul]
  cases a <;> cases b <;> cases c <;> cases d <;>
    simp [checkR, weight, neg_div]

def tensor (A B : Matrix Bool Bool ℂ) : Matrix Pair Pair ℂ :=
  Matrix.of fun i j => A i.1 j.1 * B i.2 j.2

theorem twist_not_square (A : Matrix Bool Bool ℂ) : twist ≠ tensor A A := by
  intro h
  have e := congrArg (fun M : Matrix Pair Pair ℂ => M (false,true) (false,true)) h
  have f := congrArg (fun M : Matrix Pair Pair ℂ => M (true,false) (true,false)) h
  simp [twist, tensor] at e f
  rw [mul_comm, ← e] at f
  norm_num at f

end Toda.Six
