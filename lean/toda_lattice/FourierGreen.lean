import Cosine

open Finset Matrix Toda.Newton
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T W : ℕ}

def term (k : ℕ) (y x : Site T W) :=
  wave k x.1 y.1 * kernel ((mass T k)^2) x.2 y.2

theorem term_equation (k : ℕ) (y x : Site T W) :
    (laplacian T W *ᵥ term k y) x = wave k x.1 y.1 * (if x.2 = y.2 then 1 else 0) := by
  rcases y with ⟨u,j⟩
  rcases x with ⟨t,i⟩
  let r := (mass T k)^2
  let f := fun z : Site 0 W => (op W r)⁻¹ z (0,j)
  have hl : leftValue (term k (u,j)) t i = wave k t u * leftValue f 0 i := by
    cases i using Fin.cases <;> simp [leftValue, term, kernel, f, r]
  have hr : rightValue (term k (u,j)) t i = wave k t u * rightValue f 0 i := by
    cases i using Fin.lastCases <;> simp [rightValue, term, kernel, f, r]
  have he := green_column (op_network W (sq_nonneg (mass T k))) (0,j) (0,i)
  change (op W r *ᵥ f) (0,i) = _ at he
  simp only [op_at, Prod.mk.injEq, true_and] at he
  rw [laplacian_at, hl, hr]
  change 4 * (wave k t u * f (0,i)) - (wave k (t+1) u * f (0,i) +
      wave k (t-1) u * f (0,i) + _ + _) = wave k t u * (if i = j then 1 else 0)
  rw [← add_mul, wave_equation, ← he]
  unfold r
  ring

theorem expansion (x y : Site T W) :
    green T W x y = (∑ k ∈ range (T+1), term k y x) / ((T:ℝ)+1) := by
  let a := (T:ℝ)+1
  have ha : 0 < a := by unfold a; positivity
  have he : (fun x => green T W x y) = a⁻¹ • ∑ k ∈ range (T+1), term k y := by
    apply Matrix.mulVec_injective_iff_isUnit.mpr (network T W).pd.isUnit
    funext z
    unfold green
    rw [green_column (network T W), mulVec_smul, Pi.smul_apply, smul_eq_mul,
      Matrix.mulVec_sum, Finset.sum_apply]
    simp_rw [term_equation]
    rw [← sum_mul, orthogonal]
    rcases z with ⟨t,i⟩
    rcases y with ⟨u,j⟩
    have hp : (T:ℝ)+1 ≠ 0 := ha.ne'
    simp only [Prod.mk.injEq, a]
    split_ifs <;> simp_all
  rw [div_eq_inv_mul, ← Finset.sum_apply]
  exact congrFun he x

end Toda.Cylinder.Mode
