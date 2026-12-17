module

public import TodaMatrices.SixUnitary

@[expose] public section
noncomputable section
namespace Toda.Six

def E : Matrix Bool Bool ℂ := Matrix.of fun i j => if i = false ∧ j = true then 1 else 0
def F : Matrix Bool Bool ℂ := Matrix.of fun i j => if i = true ∧ j = false then 1 else 0
def K (q : ℂ) : Matrix Bool Bool ℂ := Matrix.diagonal (fun i => if i then q⁻¹ else q)

inductive Gen | e₁ | f₁ | k₁ | e₀ | f₀ | k₀

/-- Evaluation representation and coproduct of Chapter 7. -/
def delta (q x y : ℂ) : Gen → Matrix Pair Pair ℂ
  | .e₁ => tensor E (K q) + tensor 1 E
  | .f₁ => tensor F 1 + tensor (K q⁻¹) F
  | .k₁ => tensor (K q) (K q)
  | .e₀ => tensor (x • F) (K q⁻¹) + tensor 1 (y • F)
  | .f₀ => tensor (x⁻¹ • E) 1 + tensor (K q) (y⁻¹ • E)
  | .k₀ => tensor (K q⁻¹) (K q⁻¹)

variable {q x y z : ℂ}

set_option maxHeartbeats 4000000 in
theorem jimbo_ratio (hq : q ≠ 0) (hz : z ≠ 0) (hy : y ≠ 0) (hd : q^2 ≠ z) (g : Gen) :
    checkR q z * delta q (z*y) y g = delta q y (z*y) g * checkR q z := by
  have d := sub_ne_zero.mpr hd
  apply Matrix.ext
  rintro ⟨a,b⟩ ⟨c,f⟩
  cases g <;> cases a <;> cases b <;> cases c <;> cases f <;>
    simp [delta, Matrix.mul_apply, Fintype.sum_prod_type,
      checkR, weight, tensor, K, E, F]
  all_goals field_simp
  all_goals ring

theorem jimbo (hq : q ≠ 0) (hx : x ≠ 0) (hy : y ≠ 0) (hd : q^2 ≠ x/y) (g : Gen) :
    checkR q (x/y) * delta q x y g = delta q y x g * checkR q (x/y) := by
  simpa only [div_mul_cancel₀ x hy] using jimbo_ratio hq (div_ne_zero hx hy) hy hd g

def oppositeDelta (q x y : ℂ) (g : Gen) := flip * delta q y x g * flip

theorem jimbo_opposite (hq : q ≠ 0) (hx : x ≠ 0) (hy : y ≠ 0) (hi : x/y*q^2 ≠ 1) (g : Gen) :
    checkR q⁻¹ (x/y) * oppositeDelta q x y g =
      oppositeDelta q y x g * checkR q⁻¹ (x/y) := by
  have hd : q^2 ≠ y/x := by
    intro h
    apply hi
    rw [h]
    field_simp
  rw [← opposite hq (div_ne_zero hx hy) hi, inv_div]
  unfold oppositeDelta
  have fm (M : Matrix Pair Pair ℂ) : flip * (flip * M) = M := by
    rw [← Matrix.mul_assoc, flip_sq, Matrix.one_mul]
  simp only [Matrix.mul_assoc, fm]
  rw [← Matrix.mul_assoc (checkR _ _) _ flip, jimbo hq hy hx hd g, Matrix.mul_assoc]

end Toda.Six
