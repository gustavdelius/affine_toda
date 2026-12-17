import MilestoneII

open Finset Toda.Newton Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder

variable {T W : ℕ} {a D K : ℝ}
variable {I R : Type} [Fintype I] [DecidableEq I] [Fintype R]

/-- The logarithmic Green function estimate (G1), with the physical mesh. -/
def LogBound (T W : ℕ) (a D K : ℝ) : Prop :=
  ∀ u v : Site T W, green T W u v ≤
    log (D / max (periodicDist a u v) a) / (2 * π) + K

theorem exterior_log_bound (ha : 0 < a) (hK : 0 ≤ K) (hG : LogBound T W a D K)
    (s : I → Site T W) (i : I) {d : ℝ} (hd : 0 < d) (hD : d ≤ D)
    (hδ : d ≤ delta a s i + 2 * a) :
    exteriorMax (balls (periodicDist a) a s (delta a s) i) (s i) ≤
      log (6 * D / d) / (2 * π) + K := by
  have hp := hd.trans_le hD
  apply Finset.max'_le
  intro z hz
  rcases mem_insert.mp hz with rfl | hz
  · have hl := log_nonneg ((one_le_div hd).mpr (show d ≤ 6 * D by linarith))
    positivity
  obtain ⟨y, hy, rfl⟩ := mem_image.mp hz
  have h := (mem_sdiff.mp hy).2
  simp only [balls, mem_filter, mem_univ, true_and, not_le] at h
  have hm : 0 < max (periodicDist a (s i) y) a := ha.trans_le (le_max_right _ _)
  have hh : d ≤ 6 * max (periodicDist a (s i) y) a := by
    linarith [le_max_left (periodicDist a (s i) y) a, le_max_right (periodicDist a (s i) y) a]
  refine (hG _ y).trans (add_le_add_left (div_le_div_of_nonneg_right
    (log_le_log (by positivity) ?_) (by positivity)) _)
  rw [div_le_div_iff₀ hm hd]
  nlinarith [mul_le_mul_of_nonneg_left hh hp.le]

/-- Choose d equal to the mesh at repeated sites and to the capped
separation elsewhere, or use any positive cell separation as below. -/
theorem wick_majorant (ha : 0 < a) (hK : 0 ≤ K) (hG : LogBound T W a D K)
    (s : I → Site T W) (q : I → Field R) (d : I → ℝ)
    (hd : ∀ i, 0 < d i) (hD : ∀ i, d i ≤ D) (hδ : ∀ i, d i ≤ delta a s i + 2 * a) :
    wickInteraction (green T W) s q ≤
      ∏ i, (6 * D * exp (2 * π * K) / d i) ^ (‖q i‖ ^ 2 / (4 * π)) := by
  let B := balls (periodicDist a) a s (delta a s)
  let p := fun i => mu (laplacian T W) (B i) (s i)
  let E := fun i => spread (green T W) (p i) (p i)
  obtain ⟨hc,he⟩ := newton_bound ha s q
  calc
    _ ≤ exp ((∑ i, ‖q i‖ ^ 2 * E i) / 2) := by
      apply exp_le_exp.mpr
      simp only [mul_comm (green T W _ _) _]
      exact div_le_div_of_nonneg_right (neg_le.mp hc) (by norm_num)
    _ = ∏ i, exp (‖q i‖ ^ 2 * E i / 2) := by rw [sum_div, exp_sum]
    _ ≤ _ := by
      apply prod_le_prod₀ (fun _ _ => (exp_pos _).le)
      intro i _
      have hp := (hd i).trans_le (hD i)
      have hdi := hd i
      have hm : E i ≤ log (6 * D / d i) / (2 * π) + K :=
        ((he i).trans (min_le_right _ _)).trans
          (exterior_log_bound ha hK hG s i hdi (hD i) (hδ i))
      rw [mul_div_right_comm (6 * D) (exp _) (d i), Real.rpow_def_of_pos (by positivity), log_mul
        (by positivity) (exp_pos _).ne', log_exp, exp_le_exp]
      refine (div_le_div_of_nonneg_right
        (mul_le_mul_of_nonneg_left hm (sq_nonneg _)) (by norm_num : (0:ℝ) ≤ 2)).trans_eq ?_
      field_simp
      ring

end Toda.Cylinder
