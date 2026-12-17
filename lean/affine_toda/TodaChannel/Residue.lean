module

public import TodaSector.Result

/-! A simple pole on the inside of the heat contour. Specializing the
operator formula to a one-dimensional semigroup gives the residue, including
the orientation factor, without a separate winding-number calculation. -/
@[expose] public section
noncomputable section
namespace Toda.Channel
open Complex Set MeasureTheory Sector
open scoped InnerProductSpace

variable {w z : ℂ} {a c t : ℝ}

def poleGenerator (w : ℂ) : ℂ →ₗ.[ℂ] ℂ :=
  ⟨⊤, (-w) • (⊤ : Submodule ℂ ℂ).subtype⟩

def poleFlow (w : ℂ) (t : ℝ) := exp (-(t:ℂ)*w) • (1 : ℂ →L[ℂ] ℂ)

theorem pole_realizes (w : ℂ) :
    Generation.Realizes (fun x y => y = w*x) (poleGenerator w) := by
  intro x y
  constructor
  · rintro rfl
    exact ⟨Submodule.mem_top,neg_mul w x⟩
  · rintro ⟨_,h⟩
    change -w*x = -y at h
    rw [neg_mul] at h
    exact (neg_injective h).symm

theorem pole_flow (w : ℂ) :
    Generation.CZero (fun x y => y = w*x) (poleFlow w) := by
  constructor
  · simp [poleFlow]
  · intro t u _ _
    apply ContinuousLinearMap.ext
    intro x
    change exp (-↑(t+u)*w)*x = exp (-(t:ℂ)*w)*(exp (-(u:ℂ)*w)*x)
    rw [ofReal_add,neg_add,add_mul,exp_add,mul_assoc]
  · intro x
    change ContinuousOn (fun t : ℝ => exp (-(t:ℂ)*w)*x) _
    fun_prop
  · intro x y
    have h : HasDerivAt (fun t : ℝ => poleFlow w t x) (-(w*x)) 0 := by
      change HasDerivAt (fun t : ℝ => exp (-(t:ℂ)*w)*x) _ _
      simpa using (((hasDerivAt_id' (0:ℝ)).ofReal_comp.neg.mul_const w).cexp.mul_const x)
    constructor
    · rintro rfl
      exact h.hasDerivWithinAt
    · intro d
      exact neg_injective ((d.derivWithin (uniqueDiffWithinAt_Ici 0)).symm.trans
        (h.hasDerivWithinAt.derivWithin (uniqueDiffWithinAt_Ici 0)))

theorem pole_numerical (w : ℂ) : Numerical (poleGenerator w) w.re |w.im| := by
  intro x hx
  have h : ⟪(x:ℂ), (x:ℂ)⟫_ℂ = 1 := by simp [inner_self_eq_norm_sq_to_K,hx]
  have e : ⟪(x:ℂ), -poleGenerator w x⟫_ℂ = w := by
    change ⟪(x:ℂ), -((-w) • (x:ℂ))⟫_ℂ = w
    rw [neg_smul,neg_neg,inner_smul_right,h,mul_one]
  rw [e]
  exact ⟨le_rfl,le_rfl⟩

theorem pole_resolvent (h : z ≠ w) :
    R (poleGenerator w) z = (w-z)⁻¹ • (1 : ℂ →L[ℂ] ℂ) := by
  apply LinearPMap.resolvent_eq_of_isResolventAt
  refine ⟨fun _ => Submodule.mem_top,fun y => ?_,fun x => ?_⟩
  · change -z*((w-z)⁻¹*y) - -w*((w-z)⁻¹*y) = y
    rw [← sub_mul,neg_sub_neg,mul_inv_cancel_left₀ (sub_ne_zero.mpr h.symm)]
  · change (w-z)⁻¹*(-z*(x:ℂ) - -w*(x:ℂ)) = (x:ℂ)
    rw [← sub_mul,neg_sub_neg,inv_mul_cancel_left₀ (sub_ne_zero.mpr h.symm)]

theorem pole_contour {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
    {F : ℂ → E} {f : ℂ → ℂ} {u : E} (ha : a < w.re) (hc : |w.im| < c)
    (e : ∀ z : ℂ, z ≠ w → F z = f z • u) :
    contour F a c = contour f a c • u := by
  have r (y : ℝ) (hy : |y| = c) : ray F a y = ray f a y • u := by
    have q (x : ℝ) : F (x+y*I) = f (x+y*I) • u := by
      apply e
      rintro rfl
      simp [hy] at hc
    simp only [ray,q,integral_smul_const]
  have v (y : ℝ) : F (a+y*I) = f (a+y*I) • u := by
    apply e
    rintro rfl
    simp at ha
  have hp := (abs_nonneg _).trans_lt hc
  rw [contour,contour,r (-c) (by rw [abs_neg,abs_of_pos hp]),r c (abs_of_pos hp)]
  simp only [vertical,v,intervalIntegral.integral_smul_const,smul_smul,smul_eq_mul,sub_smul]

theorem phase_pole (ha : a < w.re) (hc : |w.im| < c) (ht : 0 < t) :
    phaseIntegral (fun z => (z - w)⁻¹) a c t = exp (-(t:ℂ)*w) := by
  have e := heat_formula (pole_realizes w) (pole_flow w)
    (numerical_strip (pole_numerical w)) ha hc ((abs_nonneg _).trans_lt hc) ht
  have p (z : ℂ) (h : z ≠ w) :
      first (poleGenerator w) t z = (weight t z * (z-w)⁻¹) • (-1 : ℂ →L[ℂ] ℂ) := by
    rw [first,pole_resolvent h,← neg_sub z w,inv_neg]
    apply ContinuousLinearMap.ext
    intro x
    change weight t z * (-(z-w)⁻¹ * x) = (weight t z * (z-w)⁻¹) * (-x)
    ring
  rw [heatIntegral,pole_contour ha hc p] at e
  have q := DFunLike.congr_fun e (1:ℂ)
  simpa only [phaseIntegral,poleFlow,smul_apply,
    neg_apply,one_apply_eq_self,smul_eq_mul,
    mul_one,mul_neg,neg_mul,inv_neg,neg_neg] using q

end Toda.Channel
