import WickDensity
open Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]
open Finset Toda.NN Toda.OS Toda.Transfer
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {J : Type} [Fintype J] {l k : ℕ}
  (m : Mesh 1 L) (g : GasData J R 0)

theorem interval_sum (u v : Field (Index m.W R)) (hk : k ≤ m.T) (l : ℕ) :
    slabCoeff m g u v k l =
      (m.a^2)^l * ∑ x : Fin l → Site m.T m.W, intervalDensity m g u v k x := by
  rw [slabCoeff,ordered_sum m g _ _ _ (count_blank hk),
    ← (Equiv.arrowProdEquivProdArrow (Fin l) (fun _ => Site m.T m.W)
      (fun _ => J)).symm.sum_comp,Fintype.sum_prod_type,mul_sum,mul_sum,mul_sum]
  refine sum_congr rfl fun x _ => ?_
  rw [intervalDensity,sum_div,mul_sum,mul_sum,mul_sum]
  refine sum_congr rfl fun j _ => ?_
  rw [inv_pow]
  have h : ((2:ℝ)^l) ≠ 0 := by positivity
  field_simp
  rw [← mul_pow]
  exact charged_term m g u v k x j

theorem interval_domination (u v : Field (Index m.W R)) (k : ℕ)
    (x : Fin l → Site m.T m.W) {B : ℝ}
    (hb : ∀ j : Fin l → J, ‖slabRatio m u v k x (g.charge ∘ j)‖ ≤ B) :
    ‖intervalDensity m g u v k x‖ ≤ B * g.density (m.pairs Fin.elim0 x) := by
  rw [intervalDensity,norm_div,Real.norm_of_nonneg (by positivity : (0:ℝ) ≤ l.factorial),
    GasData.density,← mul_div_assoc,mul_sum]
  apply div_le_div_of_nonneg_right _ (by positivity)
  refine (norm_sum_le _ _).trans (sum_le_sum fun j _ => ?_)
  have he : 0 ≤ (∏ i, g.activity (j i)) * g.weightAt j (m.pairs Fin.elim0 x) :=
    mul_nonneg (prod_nonneg fun _ _ => g.nonneg _) (exp_pos _).le
  rw [speciesTerm,norm_mul,Real.norm_of_nonneg he,mul_comm B]
  exact mul_le_mul_of_nonneg_left (hb j) he

end Toda.Cylinder.Sine
