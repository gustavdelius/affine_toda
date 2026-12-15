import ShortTime
import Mathlib.Analysis.Complex.TaylorSeries
import Mathlib.Analysis.Complex.Liouville
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.OS

/-- Evaluate the Taylor terms at half the activity on the bounding circle. -/
def halfTerm (f : ℂ → ℂ) (n : ℕ) :=
  (n.factorial:ℂ)⁻¹ • ((2:ℂ)⁻¹)^n • iteratedDeriv n f 0

theorem half_series {f : ℂ → ℂ} (h : Differentiable ℂ f) :
    HasSum (halfTerm f) (f (2:ℂ)⁻¹) := by
  simpa only [sub_zero,halfTerm] using! Complex.hasSum_taylorSeries_of_entire h 0 (2:ℂ)⁻¹

theorem half_bound {f : ℂ → ℂ} {M : ℝ} (h : Differentiable ℂ f)
    (hb : ∀ z : ℂ, ‖z‖ ≤ 1 → ‖f z‖ ≤ M) (n : ℕ) :
    ‖halfTerm f n‖ ≤ M * ((2:ℝ)⁻¹)^n := by
  have he := Complex.norm_iteratedDeriv_le_of_forall_mem_sphere_norm_le (c := 0)
    (C := M) n zero_lt_one h.diffContOnCl (fun z hz => hb z (by
      rw [Metric.mem_sphere,dist_zero_right] at hz
      exact hz.le))
  rw [one_pow,div_one] at he
  rw [halfTerm,norm_smul,norm_smul,norm_inv,Complex.norm_natCast,norm_pow,norm_inv,
    Complex.norm_ofNat]
  refine (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left he (by positivity))
    (by positivity)).trans_eq ?_
  have hp : 0 < (n.factorial:ℝ) := by positivity
  field_simp

theorem half_limit {f : ℕ → ℂ → ℂ} (h : ∀ i, Differentiable ℂ (f i))
    {M : ℝ} (hb : ∀ᶠ i in atTop, ∀ z : ℂ, ‖z‖ ≤ 1 → ‖f i z‖ ≤ M)
    (hc : ∀ n, ∃ c, Tendsto (fun i => halfTerm (f i) n) atTop (𝓝 c)) :
    ∃ v, Tendsto (fun i => f i (2:ℂ)⁻¹) atTop (𝓝 v) := by
  choose c hl using hc
  have hs := (summable_geometric_of_lt_one (by norm_num : 0 ≤ (2:ℝ)⁻¹)
    (by norm_num)).mul_left M
  have ht : Tendsto (fun i => ∑' n, halfTerm (f i) n) atTop (𝓝 (∑' n, c n)) := by
    refine tendsto_tsum_of_dominated_convergence hs hl ?_
    filter_upwards [hb] with i hi
    exact half_bound (h i) hi
  exact ⟨_,ht.congr' (Eventually.of_forall fun i => (half_series (h i)).tsum_eq)⟩

end Toda.OS
