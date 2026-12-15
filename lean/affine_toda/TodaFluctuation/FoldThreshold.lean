module

public import TodaFluctuation.FoldProfile
public import Mathlib.Analysis.SpecialFunctions.Complex.Analytic

/-! Transfer the order to the physical spectral parameter and locate it
relative to the free continua [m_b², ∞). -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Real

variable {n a b : ℕ} {m : ℝ}

theorem mass_pos (hm : 0 < m) (ha : 0 < a) (h : a ≤ n) : 0 < mass m n a := by
  rcases lt_or_eq_of_le h with h|h
  · obtain ⟨u,v⟩ := bounds ha h
    exact mul_pos (by positivity) (sin_pos_of_pos_of_lt_pi u (by linarith))
  subst a
  rw [mass, half ha, sin_pi_div_two]
  positivity

def spectral (m : ℝ) (n a : ℕ) (z : ℂ) :=
  transmission (theta n a) (π/2) (kappa (mass m n n) z / (mass m n n:ℂ))

theorem spectral_order (hm : 0 < m) (ha : 0 < a) (h : a < n) :
    analyticOrderAt (spectral m n a) ((mass m n (n-a) : ℂ)^2) = 2 := by
  let M : ℂ := mass m n n
  let μ := mass m n a
  let z := M^2-(μ:ℂ)^2
  have hm' : 0 < μ := mass_pos hm ha h.le
  have hn : M ≠ 0 := Complex.ofReal_ne_zero.mpr (mass_pos hm (show 0 < n by omega) le_rfl).ne'
  have e : z = (mass m n (n-a) : ℂ)^2 := by
    unfold z M μ
    exact_mod_cast (threshold h m).2
  have ep : M^2-z ∈ Complex.slitPlane := by
    rw [show M^2-z = (μ:ℂ)^2 from sub_sub_cancel _ _, ← Complex.ofReal_pow,
      Complex.ofReal_mem_slitPlane]
    positivity
  let y := fun w => kappa M w / M
  have hy : AnalyticAt ℂ y z := by
    have hk : AnalyticAt ℂ (kappa M) z :=
      (analyticAt_const.sub analyticAt_id).cpow analyticAt_const ep
    exact hk.div_const
  have dy : deriv y z ≠ 0 := by
    have dy : HasDerivAt y (-(2*(μ:ℂ))⁻¹ / M) z := (kappa_deriv hm' M).div_const M
    rw [dy.deriv]
    exact div_ne_zero (neg_ne_zero.mpr (inv_ne_zero
      (mul_ne_zero two_ne_zero (Complex.ofReal_ne_zero.mpr hm'.ne')))) hn
  have ey : y z = (sin (theta n a):ℂ) := by
    change kappa M (M^2-(μ:ℂ)^2) / M = _
    rw [kappa_at hm', div_eq_iff hn, mul_comm]
    unfold M μ
    exact_mod_cast (threshold h m).1.symm
  rw [← e]
  change analyticOrderAt (transmission (theta n a) (π/2) ∘ y) z = 2
  rw [analyticOrderAt_comp_of_deriv_ne_zero hy dy, ey]
  exact double_order (bounds ha h).1 (bounds ha h).2

def continuum (m : ℝ) (n : ℕ) : Set ℝ :=
  {z | ∃ b : ℕ, 0 < b ∧ b ≤ n ∧ mass m n b ^ 2 ≤ z}

theorem not_isolated (h : a < n) (m : ℝ) {ε : ℝ} (hε : 0 < ε) :
    ∃ t ∈ continuum m n, mass m n (n-a)^2 < t ∧ t < mass m n (n-a)^2 + ε := by
  refine ⟨mass m n (n-a)^2 + ε/2, ⟨n-a, by omega, Nat.sub_le _ _, by linarith⟩,
    by linarith, by linarith⟩

theorem strict_thresholds (hm : 0 < m) (hb : 0 < b) (h : b < a) (ha : a ≤ n) :
    mass m n b ^ 2 < mass m n a ^ 2 := by
  have e : n - (n - a) = a := by omega
  simpa only [e] using below (a := n-a) (n := n) hm hb (by omega)

theorem bottom (hm : 0 < m) (hn : 0 < n) : IsLeast (continuum m n) (mass m n 1 ^ 2) := by
  refine ⟨⟨1, by decide, hn, le_rfl⟩, ?_⟩
  rintro t ⟨b,hb,h,e⟩
  rcases eq_or_lt_of_le (show 1 ≤ b by omega) with rfl | h'
  · exact e
  exact (strict_thresholds hm (by decide) h' h).le.trans e

end Toda.Folded
