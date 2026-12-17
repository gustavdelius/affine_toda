module

public import TodaFluctuation.Variation

/-! Elementary families and differentiation of the fluctuation equation. -/
@[expose] public section
noncomputable section
namespace Toda.Probe
open Complex Filter Topology

variable {z : ℂ}

theorem smooth_const (r : ℂ) : Smooth (fun _ => r) := by
  refine ⟨differentiable_const _, ?_⟩
  simp [deriv_const']

theorem fixed {u : ℝ → ℂ} (hu : Smooth u) : Vary (fun _ => u) 0 z := by
  refine ⟨fun _ => hu, smooth_const 0, fun x => hasDerivAt_const _ _, ?_, ?_⟩
  all_goals intro x; simp [hasDerivAt_const]

theorem scale {t : ℂ → ℂ} {r : ℂ} (dt : HasDerivAt t r z) :
    Vary (fun w _ => t w) (fun _ => r) z := by
  refine ⟨fun w => smooth_const _, smooth_const _, fun _ => dt, ?_, ?_⟩
  all_goals intro x; simp [deriv_const', hasDerivAt_const]

theorem exponential {t : ℂ → ℂ} {r : ℂ} (dt : HasDerivAt t r z) :
    Vary (fun w x => exp (t w*x)) (fun x => exp (t z*x)*(r*x)) z := by
  let E (w : ℂ) (x : ℝ) := exp (t w*x)
  let F (x : ℝ) := r * (x:ℂ)
  have e (w x) : HasDerivAt (E w) (E w x * t w) x := by
    simpa only [E, ofReal_one, mul_one] using
      (((hasDerivAt_id' x).ofReal_comp.const_mul (t w)).cexp)
  have p (x) : HasDerivAt F r x := by
    simpa only [F, ofReal_one, mul_one] using (hasDerivAt_id' x).ofReal_comp.const_mul r
  have d (w) : deriv (E w) = fun x => E w x*t w := funext fun x => (e w x).deriv
  have q : deriv F = fun _ => r := funext fun x => (p x).deriv
  have s (w) : Smooth (E w) := by
    refine ⟨fun x => (e w x).differentiableAt, ?_⟩
    rw [d]
    exact fun x => ((e w x).mul_const _).differentiableAt
  have u : Smooth F := by
    refine ⟨fun x => (p x).differentiableAt, ?_⟩
    rw [q]
    exact differentiable_const _
  have g (x : ℝ) : HasDerivAt (fun w => E w x) (E z x * F x) z :=
    (dt.mul_const (x:ℂ)).cexp
  change Vary E (E z*F) z
  refine ⟨s, smooth_mul (s z) u, g, ?_, ?_⟩
  · intro x
    rw [deriv_mul ((s z).1 x) (u.1 x), q]
    simp only [d]
    refine ((g x).mul dt).congr_deriv ?_
    ring
  · intro x
    have dd (w) : deriv (deriv (E w)) x = E w x * t w * t w := by
      rw [d, ((e w x).mul_const _).deriv]
    rw [twice_mul _ _ (s z) u, dd z, d, q, deriv_const]
    simp only [dd]
    refine (((g x).mul dt).mul dt).congr_deriv ?_
    simp only [Pi.mul_apply]
    ring

variable {h : ℕ} [NeZero h]
omit [NeZero h] in
theorem differentiated {m : ℂ} {T : Profile h} {f : ℂ → Profile h} {g : Profile h}
    (a : ∀ j, Vary (fun w => f w j) (g j) z)
    (sol : ∀ᶠ w in 𝓝 z, modeEq m w T (f w)) (j : ZMod h) (x : ℝ) :
    deriv (deriv (g j)) x + z * g j x + f z j x =
      weight m T j x * (2 * g j x - g (j-1) x - g (j+1) x) := by
  have l := ((a j).bend x).add ((hasDerivAt_id' z).mul ((a j).val x))
  have r := (((((a j).val x).const_mul 2).sub ((a (j-1)).val x)).sub
    ((a (j+1)).val x)).const_mul (weight m T j x)
  have e := l.unique (r.congr_of_eventuallyEq (sol.mono fun w hw => hw j x))
  linear_combination e

end Toda.Probe
