module

public import TodaResolvent.RegularSolve

/-! Remove a common simple zero of a wave and its transmission factor.
Differentiate the equation at the removable point. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Complex Filter Topology Toda.Probe Toda.Domain Toda.HalfPlane

variable {h : ℕ} [NeZero h] {z : ℂ} {L : ℝ → ZMod h → ZMod h → ℂ}
  {F : ℂ → Profile h} {X : ℂ → ℂ}

def divide (F : ℂ → Profile h) (X : ℂ → ℂ) (z w : ℂ) : Profile h :=
  fun i x => dslope (fun t => F t i x) z w / dslope X z w

omit [NeZero h] in
theorem divide_off (zero : F z = 0) (atX : X z = 0) {w : ℂ} (ne : w ≠ z) :
    divide F X z w = (X w)⁻¹ • F w := by
  funext i x
  simp only [divide,dslope_of_ne _ ne,slope_def_module,zero,Pi.zero_apply,atX,
    sub_zero,smul_eq_mul,Pi.smul_apply]
  rw [mul_div_mul_left _ _ (inv_ne_zero (sub_ne_zero.mpr ne)),div_eq_mul_inv,mul_comm]

omit [NeZero h] in
theorem divide_analytic (ax : AnalyticAt ℂ X z) (dx : deriv X z ≠ 0)
    (j : ZMod h) (x : ℝ) (af : AnalyticAt ℂ (fun w => F w j x) z) :
    AnalyticAt ℂ (fun w => divide F X z w j x) z :=
  (af.dslope _).div (ax.dslope _) (by rwa [dslope_same])

theorem derive_zero (zero : F z = 0) {g : Profile h}
    (v : ∀ i, Vary (fun w => F w i) (g i) z)
    (sol : ∀ᶠ w in 𝓝[≠] z, op L w (F w) = 0) :
    op L z g = 0 := by
  have e : ∀ᶠ w in 𝓝 z, op L w (F w) = 0 := by
    rw [eventually_nhdsWithin_iff] at sol
    filter_upwards [sol] with w hw
    by_cases eq : w = z
    · subst w
      rw [zero]
      funext j y
      simp [op,applyV]
    · exact hw eq
  funext i x
  have d := HasDerivAt.fun_sum (u := Finset.univ) (fun j _ => ((v j).val x).const_mul (L x i j))
  have t := (d.sub ((hasDerivAt_id' z).mul ((v i).val x))).sub ((v i).bend x)
  have f : (fun w => (0:ℂ)) =ᶠ[𝓝 z] fun w => op L w (F w) i x :=
    e.mono fun w hw => (congrFun (congrFun hw i) x).symm
  have l := (t.congr_of_eventuallyEq f).unique (hasDerivAt_const z (0:ℂ))
  simpa only [zero,Pi.zero_apply,mul_zero,zero_add,op,applyV] using! l

theorem divide_sol (zero : F z = 0) (atX : X z = 0)
    (a : ∀ i, Expr z (fun w => F w i))
    (sol : ∀ᶠ w in 𝓝[≠] z, op L w (F w) = 0) :
    ∀ᶠ w in 𝓝 z, op L w (divide F X z w) = 0 := by
  choose g v using fun i => show ∃ e, Vary (fun w => F w i) e z by
    obtain ⟨q,_,u⟩ := variation (a i)
    exact ⟨_,u.self_of_nhds⟩
  have center : divide F X z z = (deriv X z)⁻¹ • g := by
    funext i x
    rw [divide,dslope_same,dslope_same,((v i).val x).deriv,div_eq_mul_inv,mul_comm]
    rfl
  have solAux := sol
  rw [eventually_nhdsWithin_iff] at sol
  filter_upwards [sol] with w hw
  by_cases e : w = z
  · rw [e,center]
    exact scale_sol (fun i => (v i).tangent) (derive_zero zero v solAux) _
  · rw [divide_off zero atX e]
    exact scale_sol (fun i => (v i).space w) (hw e) _

end Toda.Regular
