module

public import TodaSector.Vertical

/-! Operator-norm heat formula with the sign of the chapter. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

def heatIntegral (A : E →ₗ.[ℂ] E) (a c t : ℝ) :=
  (-2 * Real.pi * I : ℂ)⁻¹ • contour (first A t) a c

variable {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω w : ℝ}
variable (p : Generation.Realizes G A) (u : Generation.CZero G U)
include p u

theorem heat_formula (s : Strip A α v) (ha : a < α) (hc : v < c) (hp : 0 < c)
    (ht : 0 < t) : heatIntegral A a c t = U t := by
  obtain ⟨C,ω,_,g⟩ := Heat.growth u.law u.zero u.strong
  obtain ⟨w,hw,hw'⟩ := ((eventually_gt_atTop ω).and (eventually_gt_atTop (-a))).exists
  have l := left_exists p u
  have m := tendsto_nhds_unique (deform_second s l ha hc ht hp (b := -w) (by linarith))
    (vertical_operator p u s g hw (by linarith) ht)
  rw [reduce s l ha hc ht hp,mul_comm _ (t:ℂ),mul_smul] at m
  have e := smul_right_injective (E →L[ℂ] E) (ofReal_ne_zero.mpr ht.ne') m
  rw [heatIntegral,e,inv_smul_smul₀ (by exact mul_ne_zero (mul_ne_zero (by norm_num) (ofReal_ne_zero.mpr Real.pi_ne_zero)) I_ne_zero)]

theorem deform_heat (s : Strip A α v) {a₁ a₂ c₁ c₂ : ℝ}
    (h₁ : a₁ < α) (h₂ : a₂ < α) (q₁ : v < c₁) (q₂ : v < c₂)
    (r₁ : 0 < c₁) (r₂ : 0 < c₂) (ht : 0 < t) :
    heatIntegral A a₁ c₁ t = heatIntegral A a₂ c₂ t :=
  (heat_formula p u s h₁ q₁ r₁ ht).trans (heat_formula p u s h₂ q₂ r₂ ht).symm

end Toda.Sector
