import Majorant

open Finset Real
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder

variable {T W : ℕ} {a D K γ : ℝ}
variable {I R : Type} [Fintype I] [DecidableEq I] [Fintype R]

def cutoff (T W : ℕ) (a : ℝ) := min (((T:ℝ)+1)*a) (((W:ℝ)+2)*a) / 4

theorem cell_comparison (ha : 0 < a) (s : I → Site T W) (i : I) {d : ℝ}
    (hc : d ≤ cutoff T W a)
    (h : ∀ j, i ≠ j → d ≤ periodicDist a (s i) (s j) + 2 * a) :
    d ≤ delta a s i + 2 * a := by
  rw [← sub_le_iff_le_add]
  unfold delta
  apply Finset.le_min'
  intro z hz
  rcases mem_insert.mp hz with rfl | hz
  · exact (sub_le_self _ (by positivity)).trans hc
  obtain ⟨j,hj,rfl⟩ := mem_image.mp hz
  exact sub_le_iff_le_add.mpr (h j (mem_erase.mp hj).1.symm)

def prefactor (D K γ : ℝ) := (6 * D * exp (2 * π * K)) ^ γ

theorem cell_majorant (ha : 0 < a) (hK : 0 ≤ K) (hG : LogBound T W a D K)
    (s : I → Site T W) (q : I → Field R) (d : I → ℝ)
    (hq : ∀ i, ‖q i‖ ^ 2 / (4 * π) ≤ γ)
    (hD : cutoff T W a ≤ D) (hd : ∀ i, 0 < d i) (hc : ∀ i, d i ≤ cutoff T W a)
    (h : ∀ i j, i ≠ j → d i ≤ periodicDist a (s i) (s j) + 2 * a) :
    wickInteraction (green T W) s q ≤
      prefactor D K γ ^ Fintype.card I * ∏ i, d i ^ (-γ) := by
  refine (wick_majorant ha hK hG s q d hd (fun i => (hc i).trans hD)
    (fun i => cell_comparison ha s i (hc i) (h i))).trans ?_
  rw [← card_univ, ← prod_const, ← prod_mul_distrib]
  apply prod_le_prod₀
  · intro i _
    have hp := (hd i).trans_le ((hc i).trans hD)
    have := hd i
    positivity
  intro i _
  have hp := (hd i).trans_le ((hc i).trans hD)
  have h1 : 1 ≤ 6 * D * exp (2 * π * K) / d i := by
    rw [one_le_div (hd i)]
    exact ((hc i).trans hD).trans ((show D ≤ 6 * D by linarith).trans
      (le_mul_of_one_le_right (by positivity) (one_le_exp_iff.mpr (by positivity))))
  refine (rpow_le_rpow_of_exponent_le h1 (hq i)).trans_eq ?_
  rw [prefactor, div_rpow (by positivity) (hd i).le, rpow_neg (hd i).le, div_eq_mul_inv]

end Toda.Cylinder
