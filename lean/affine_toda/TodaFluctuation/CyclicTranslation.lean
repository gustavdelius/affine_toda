module

public import TodaFluctuation.CyclicField
public import Mathlib.Analysis.Calculus.LogDeriv

/-! At b = a, the common leading term cancels between neighbouring
roots, leaving the square-integrable spatial translation mode. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical Filter Topology MeasureTheory Complex
variable {h : ℕ} [NeZero h] (m : ℝ) (a : ZMod h) (ξ : ℂ) (j : ZMod h)

omit [NeZero h] in
theorem self_zero : κ m a a = particleMass m a ∧ energy m a a = 0 := by
  simp [κ, energy]

theorem translation (x : ℝ) :
    logDeriv (fun y => tau a j m 0 ξ y 0) x -
    logDeriv (fun y => tau a (j-1) m 0 ξ y 0) x =
    particleMass m a * exp ξ * field m a a ξ j x := by
  have e (i : ZMod h) : logDeriv (fun y => tau a i m 0 ξ y 0) x =
      particleMass m a * exp ξ * mode m a a ξ i x := by
    let M : ℂ := particleMass m a
    have d := (((((hasDerivAt_id' x).ofReal_comp).const_mul M).add_const ξ).cexp.const_mul
      (wave a i)).const_add 1
    simp only [logDeriv, mode, tau, pulse, (self_zero m a).1, cosh_zero, mul_one,
      ofReal_zero, zero_mul, sub_zero, Pi.div_apply]
    unfold M at d
    rw [d.deriv, Complex.exp_add]
    push_cast
    ring
  rw [e, e, field, mul_sub]

private theorem translated_right (hm : 0 < m) (ha : a ≠ 0) :
    Tendsto (mode m a a ξ j) atTop (𝓝 (exp (-ξ))) := by
  have v := mode_right m a a ξ j hm ha
  simpa [wave, (self_zero m a).1] using! v

private theorem translate_identity (x : ℝ) (reg : ∀ i y, tau a i m 0 ξ y 0 ≠ 0) :
    (Real.exp (-(-particleMass m a)*x):ℂ) * field m a a ξ j x =
    mode m a a ξ j x * mode m a a ξ (j-1) x *
      ((wave a (j-1))⁻¹ - (wave a j)⁻¹) := by
  have n := reg j x
  have p := reg (j-1) x
  have u : wave a j ≠ 0 := phase_ne _
  have v : wave a (j-1) ≠ 0 := phase_ne _
  simp only [field, mode, (self_zero m a).1, neg_neg, ofReal_exp, ofReal_mul]
  field_simp
  unfold tau
  ring

theorem translation_l2 (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ i y, tau a i m 0 ξ y 0 ≠ 0) :
    MemLp (field m a a ξ j) 2 volume := by
  have nt : (wave a (j-1))⁻¹ - (wave a j)⁻¹ ≠ 0 := by
    rw [sub_ne_zero, Ne, inv_inj]
    exact (sub_ne_zero.mp (channel_ne a j ha)).symm
  have t := ((translated_right m a ξ j hm ha).mul
    (translated_right m a ξ (j-1) hm ha)).mul_const ((wave a (j-1))⁻¹ - (wave a j)⁻¹)
  have l := field_left m a a ξ j hm ha
  rw [(self_zero m a).1] at l
  have n := exp_ne_zero (-ξ)
  apply (mem_iff (q := -particleMass m a) (field_continuous m a a ξ j reg)
    (particle_positive ha hm) (mul_ne_zero (mul_ne_zero n n) nt) l ?_).mpr
  · exact neg_neg_of_pos (particle_positive ha hm)
  · simp_rw [fun x => translate_identity m a ξ j x reg]
    exact t

end Toda.Cyclic
