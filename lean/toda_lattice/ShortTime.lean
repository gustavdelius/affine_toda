import DiscRescale
open Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Transfer Real
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  {a : ℕ → ℝ} {T W : ℕ → ℕ}
  (ha : ∀ k, 0 < a k) (ht : ∀ k, ((T k:ℝ)+1)*a k = P)
  (hw : ∀ k, ((W k:ℝ)+2)*a k = L) (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
  (g : GasData J R 0) (hq : ∀ j, ‖g.charge j‖^2 < 4*π)
include hz hL hq

theorem comparison_time {A : ℝ} (hA : 1 < A) :
    let m := fun k => square (ha k) (ht k) (hw k)
    ∃ C : ℝ, 0 ≤ C ∧ ∀ k n : ℕ, ‖normalizedStep (m k) g ^ n - reference (m k) R ^ n‖ ≤
      2 * Real.exp (C * (n*a k)) / A := by
  intro m
  have hp := zero_lt_one.trans hA
  let G := enlarge g hp.le
  obtain ⟨C,hC,hb⟩ := stable_steps ha ht hw hz hL (balancedGas G) (split_small G hq)
  refine ⟨C,hC,fun k n => ?_⟩
  have he : ‖(A:ℂ)⁻¹‖ < 1 := by
    rw [norm_inv,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hp]
    exact inv_lt_one_of_one_lt₀ hA
  have h : ‖discStep (m k) G (A:ℂ)⁻¹ ^ n - discStep (m k) G 0 ^ n‖ ≤
      2 * Real.exp (C * (n*a k)) * ‖(A:ℂ)⁻¹‖ :=
    family_schwarz (freeScale (m k) R) (halfPotential (m k) G) n
      (disc_power (m k) G C (hb k) n) he
  rw [disc_zero,show discStep (m k) G (A:ℂ)⁻¹ = _ from disc_rescale (m k) g hp,
    norm_inv,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hp,← div_eq_mul_inv] at h
  exact h

theorem short_time :
    let m := fun k => square (ha k) (ht k) (hw k)
    ∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧ ∀ k n : ℕ, n * a k ≤ δ →
      ‖normalizedStep (m k) g ^ n - reference (m k) R ^ n‖ < ε := by
  intro m ε hε
  obtain ⟨A,hA⟩ := exists_gt (max 1 (2 * Real.exp 1 / ε))
  obtain ⟨h1,h2⟩ := max_lt_iff.mp hA
  obtain ⟨C,hC,hb⟩ := comparison_time ha ht hw hz hL g hq h1
  have hp := zero_lt_one.trans h1
  refine ⟨1/(C+1),by positivity,fun k n hn => ?_⟩
  have he : C * (n * a k) ≤ 1 := by
    apply (mul_le_mul_of_nonneg_left hn hC).trans
    rw [← mul_div_assoc,mul_one,div_le_one (by positivity)]
    linarith
  refine (hb k n).trans_lt ?_
  rw [div_lt_iff₀ hp]
  rw [div_lt_iff₀ hε,mul_comm A] at h2
  exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr he) (by norm_num)) h2

theorem short_limit (n : ℕ → ℕ) (hn : Tendsto (fun k => (n k:ℝ) * a k) atTop (𝓝 0)) :
    let m := fun k => square (ha k) (ht k) (hw k)
    Tendsto (fun k => ‖normalizedStep (m k) g ^ n k - reference (m k) R ^ n k‖)
      atTop (𝓝 0) := by
  intro m
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨δ,hδ,h⟩ := short_time ha ht hw hz hL g hq ε hε
  filter_upwards [hn.eventually (gt_mem_nhds hδ)] with k hk
  rw [dist_zero_right,Real.norm_eq_abs,abs_of_nonneg (norm_nonneg _)]
  exact h _ _ (le_of_lt hk)

end Toda.OS
