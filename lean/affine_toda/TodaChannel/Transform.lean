module

public import TodaChannel.Momentum
public import TodaChannel.Stieltjes

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

def wave (M k : ℝ) := M^2+k^2
def density (b : ℂ) (k : ℝ) : ℂ := 2*b/(Real.pi*((k:ℂ)^2+b^2))
def pairPhase (M : ℝ) (b z : ℂ) :=
  (z - energy M b)⁻¹ - ∫ k : ℝ in Ioi 0, density b k * (z - ↑(wave M k))⁻¹

theorem pair_split {s : ℂ} (hb : 0 < b.re) (hs : 0 < s.re)
    (eq : s^2 = (M:ℂ)^2-z) (hne : z ≠ energy M b) :
    pairPhase M b z = b / (s * (z - energy M b)) := by
  have h : s^2 ≠ b^2 := by
    intro e
    apply hne
    unfold energy
    linear_combination eq - e
  have i : (∫ k : ℝ in Ioi 0, density b k * (z - ↑(wave M k))⁻¹) = -(s*(s+b))⁻¹ := by
    rw [← stieltjes hb hs h,← integral_neg]
    refine integral_congr_ae (Eventually.of_forall fun k => ?_)
    have e : z - ↑(wave M k) = -((k:ℂ)^2+s^2) := by
      rw [wave,ofReal_add,ofReal_pow,ofReal_pow,eq]
      ring
    simp only [e,inv_neg,mul_neg,density]
  rw [pairPhase,i,sub_neg_eq_add]
  have y : s ≠ 0 := slitPlane_ne_zero (.inl hs)
  have x : s+b ≠ 0 := slitPlane_ne_zero (.inl (by rw [add_re]; exact add_pos hs hb))
  have n := sub_ne_zero.mpr hne
  field_simp
  unfold energy
  linear_combination eq

theorem pair_chain (hb : 0 < b.re) (h : (M:ℂ)^2-z ∈ slitPlane) (hne : z ≠ energy M b) :
    (-2*I*b/(momentum M z ^ 2 + b^2)) * deriv (momentum M) z = pairPhase M b z := by
  have e : sqrt ((M:ℂ)^2-z) ^ 2 = (M:ℂ)^2-z := by
    rw [sqrt_eq_exp (slitPlane_ne_zero h),sq (exp _),← exp_add,add_halves,exp_log (slitPlane_ne_zero h)]
  rw [pair_split hb (right_sqrt h) e hne,(momentum_deriv h).deriv,momentum_sq h,
    show z - (M:ℂ)^2 + b^2 = z - energy M b by unfold energy; ring]
  rw [div_mul_div_comm,show -2*I*b*I = 2*b by
    rw [show -2*I*b*I = -2*b*I^2 by ring,I_sq]; ring]
  rw [show (z-energy M b)*(2*sqrt ((M:ℂ)^2-z)) = 2*(sqrt ((M:ℂ)^2-z)*(z-energy M b)) by ring]
  exact mul_div_mul_left _ _ (by norm_num)

theorem density_integrable (M : ℝ) (hb : 0 < b.re) (ht : 0 < t) :
    IntegrableOn (fun k => density b k * weight t ↑(wave M k)) (Ioi (0:ℝ)) := by
  refine (poisson_int hb).norm.mono' ?_ ?_
  · have r : Continuous (fun k => weight t ↑(wave M k)) := by unfold weight wave; fun_prop
    exact (poisson_int hb).aestronglyMeasurable.mul r.aestronglyMeasurable
  filter_upwards with k
  rw [norm_mul,weight_norm,ofReal_re]
  exact mul_le_of_le_one_right (norm_nonneg _) (Real.exp_le_one_iff.mpr
    (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr ht.le) (by unfold wave; positivity)))

end Toda.Channel
