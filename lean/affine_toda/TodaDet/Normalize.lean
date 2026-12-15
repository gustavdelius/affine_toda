module

public import TodaDet.Nuclear

/-! Separate the directions from the summable masses in a nuclear
expansion. This also works for zero vectors. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    {ι β : Type} {u v : ι → E} {A : E →L[ℂ] E} {d : ℂ}

def direction (x : E) := (‖x‖ : ℂ)⁻¹ • x

theorem direction_bound (x : E) : ‖direction x‖ ≤ 1 := by
  by_cases p : x = 0
  · simp [p,direction]
  rw [direction,norm_smul,norm_inv,Complex.norm_real,Real.norm_of_nonneg (norm_nonneg _),
    inv_mul_cancel₀ (norm_ne_zero_iff.mpr p)]

theorem restore (x : E) : (‖x‖ : ℂ) • direction x = x := by
  by_cases p : x = 0
  · simp [p,direction]
  rw [direction,smul_smul,mul_inv_cancel₀ (Complex.ofReal_ne_zero.mpr (norm_ne_zero_iff.mpr p)),
    one_smul]

theorem row (x y : E) :
    (‖x‖ : ℂ) * inner ℂ (direction x) y = inner ℂ x y := by
  simpa only [inner_smul_left,Complex.conj_ofReal] using
    congrArg (fun z => inner ℂ z y) (restore x)

theorem col (x y : E) :
    (‖x‖ : ℂ) * inner ℂ y (direction x) = inner ℂ y x := by
  simpa only [inner_smul_right] using congrArg (fun z => inner ℂ y z) (restore x)

theorem gram (u v : ι → E) (s : Finset ι) :
    (1 + Matrix.of (fun i j : s => inner ℂ (v i) (u j))).det =
    (1 + Matrix.of (fun i j : s =>
      inner ℂ (direction (v i)) (direction (u j)) * (↑(‖u j‖ * ‖v j‖) : ℂ))).det := by
  let D := Matrix.diagonal (fun i : s => (‖v i‖:ℂ))
  let M := Matrix.of (fun i j : s => inner ℂ (direction (v i)) (u j))
  have l : D * M = Matrix.of (fun i j : s => inner ℂ (v i) (u j)) := by
    ext i j
    simp only [D,M,Matrix.diagonal_mul,Matrix.of_apply,row]
  rw [← l,Matrix.det_one_add_mul_comm]
  congr 2
  ext i j
  simp only [D,M,Matrix.mul_diagonal,Matrix.of_apply,Complex.ofReal_mul]
  rw [← mul_assoc,mul_comm _ (↑‖u j‖ : ℂ),col]

end Toda.Det
