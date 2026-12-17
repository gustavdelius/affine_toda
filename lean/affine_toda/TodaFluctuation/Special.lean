module

public import TodaFluctuation.VariationWave
public import TodaFluctuation.FoldProfile

/-! The spectral jet of the folded profile, including both mixed derivatives. -/
@[expose] public section
noncomputable section
namespace Toda.Pair
open Toda.Probe Toda.Folded Complex

theorem kappa_square (M w : ℂ) : M^2 - (kappa M w)^2 = w := by
  unfold kappa
  by_cases h : M^2-w = 0
  · rw [h, sqrt_zero]
    linear_combination h
  rw [sqrt_eq_exp h, sq (exp _), ← exp_add, add_halves, exp_log h, sub_sub_cancel]

theorem varied {μ : ℝ} (h : 0 < μ) (M b c d : ℂ)
    (reg : ∀ x, tau c d μ x ≠ 0) :
    Vary (fun w x => b * profile c d μ x (kappa M w))
      (fun x => b * tangent c d μ x) (M^2-(μ:ℂ)^2) := by
  let z := M^2-(μ:ℂ)^2
  have r : Smooth (R μ) := (exponential (hasDerivAt_const z (μ:ℂ))).space z
  have ht : Smooth (tau c d μ) := by
    unfold tau
    simpa only [sq, Pi.add_def, Pi.mul_def] using
      smooth_add (smooth_add (smooth_const 1) (smooth_mul (smooth_const c) r))
        (smooth_mul (smooth_const d) (smooth_mul r r))
  have inv := smooth_div (smooth_const 1) ht reg
  have e := exponential (kappa_deriv h M)
  have a := scale ((factor_deriv (ofReal_ne_zero.mpr h.ne')).comp_of_eq _
    (kappa_deriv h M) (kappa_at h M).symm)
  have l := vary_mul (fixed (smooth_mul (smooth_const c) r)) a
  have q := vary_mul (fixed (smooth_mul (smooth_const d) (smooth_mul r r))) (vary_mul a a)
  have v := vary_mul (fixed (smooth_const b))
    (vary_mul (vary_mul e (vary_add (vary_add (fixed (smooth_const 1)) l) q)) (fixed inv))
  suffices ∃ g, Vary (fun w x => b * profile c d μ x (kappa M w)) g z by
    obtain ⟨g,hg⟩ := this
    have ident : g = fun x => b * tangent c d μ x :=
      funext fun x => (hg.val x).unique ((lambda_deriv h c d M x).const_mul b)
    exact ident ▸ hg
  have pack {F G} (hg : Vary F G z) : ∃ g, Vary F g z := ⟨_,hg⟩
  simpa only [Pi.mul_def, Pi.add_def, Pi.div_def, Function.comp_apply, profile,
    R, sq, div_eq_mul_inv, Pi.inv_apply, one_mul] using pack v

end Toda.Pair
