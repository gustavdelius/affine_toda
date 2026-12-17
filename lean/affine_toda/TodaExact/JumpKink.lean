module

public import TodaExact.Jump
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
public import Mathlib.Tactic.Positivity

/-! Exact nonlinear absorption and emission at the defect rapidity.
The rescaled limits are taken at fixed real x on either side of the defect. -/
@[expose] public section
noncomputable section
namespace Toda.Jump
open Real Filter Topology

def profile (β u : ℝ) := 4/β * arctan (exp u)

def phase (m θ c x t : ℝ) := decay m θ*x - rate m θ*t + c

def kink (β m θ c x t : ℝ) := profile β (phase m θ c x t)

theorem profile_derivative {β : ℝ} (hβ : β ≠ 0) (u : ℝ) :
    HasDerivAt (profile β) (2/β * sin (β/2 * profile β u)) u := by
  have e (x : ℝ) : sin (2 * arctan x) = 2*x / (1+x^2) := by
    rw [sin_two_mul, sin_arctan, cos_arctan, ← mul_div_assoc 2 x, div_mul_div_comm,
      ← sq (√(1+x^2)), sq_sqrt (by positivity), mul_one]
  have a : β/2 * profile β u = 2 * arctan (exp u) := by
    unfold profile
    field_simp
    norm_num
  rw [a, e]
  convert ((Real.hasDerivAt_exp u).arctan.const_mul (4/β)) using 1
  · rfl
  ring

/-- Light-cone derivatives of the kink are computed using the actual partial
derivatives in space and time, in the normalization ∂± = ∂t ± ∂x. -/
theorem kink_derivatives {β : ℝ} (hβ : β ≠ 0) (m θ c x t : ℝ) :
    let K := kink β m θ c
    let dt := deriv (K x) t
    let dx := deriv (fun y => K y t) x
    dt + dx = 2 * m * exp (-θ) / β * sin (β/2 * K x t) ∧
    dt - dx = -(2 * m * exp θ / β) * sin (β/2 * K x t) := by
  dsimp only
  have hx : HasDerivAt (fun y => phase m θ c y t) (decay m θ) x := by
    simpa only [mul_one] using!
      ((((hasDerivAt_id' x).const_mul (decay m θ)).sub_const (rate m θ*t)).add_const c)
  have ht : HasDerivAt (phase m θ c x) (-rate m θ) t := by
    simpa only [mul_one] using!
      ((((hasDerivAt_id' t).const_mul (rate m θ)).const_sub (decay m θ*x)).add_const c)
  have ep := profile_derivative hβ (phase m θ c x t)
  have ex : HasDerivAt (fun y => kink β m θ c y t)
      (2/β * sin (β/2 * kink β m θ c x t) * decay m θ) x := ep.comp x hx
  have et : HasDerivAt (kink β m θ c x)
      (2/β * sin (β/2 * kink β m θ c x t) * -rate m θ) t := ep.comp t ht
  rw [et.deriv, ex.deriv]
  constructor
  · linear_combination (2/β * sin (β/2 * kink β m θ c x t)) * (rates m θ).1
  · linear_combination -(2/β * sin (β/2 * kink β m θ c x t)) * (rates m θ).2

/-- Nonlinear type I₋ conditions at the jump. -/
def defect (β m θ : ℝ) (φ ψ : ℝ → ℝ → ℝ) (t : ℝ) : Prop :=
  let plus := fun f : ℝ → ℝ → ℝ => deriv (f 0) t + deriv (fun x => f x t) 0
  let minus := fun f : ℝ → ℝ → ℝ => deriv (f 0) t - deriv (fun x => f x t) 0
  plus φ - plus ψ = -(2 * m * exp (-θ) / β) * sin (β/2 * (φ 0 t + ψ 0 t)) ∧
  minus φ + minus ψ = 2 * m * exp θ / β * sin (β/2 * (φ 0 t - ψ 0 t))

theorem emission {β : ℝ} (hβ : β ≠ 0) (m θ c t : ℝ) :
    defect β m θ (fun _ _ => 0) (kink β m θ c) t := by
  have e := kink_derivatives hβ m θ c 0 t
  dsimp only [defect] at *
  rw [e.1, e.2]
  simp

theorem absorption {β : ℝ} (hβ : β ≠ 0) (m θ c t : ℝ) :
    defect β m θ (kink β m θ c) (fun _ _ => 2*π/β) t := by
  have e := kink_derivatives hβ m θ c 0 t
  dsimp only [defect] at *
  rw [e.1, e.2, mul_add (β/2), mul_sub (β/2),
    show β/2*(2*π/β) = π by field_simp, sin_add_pi, sin_sub_pi]
  simp

private theorem ratio (β c : ℝ) :
    Tendsto (fun u => profile β (u+c) / exp u) atBot (𝓝 (4/β * exp c)) := by
  have d : Tendsto (fun z : ℝ => arctan z / z) (𝓝[>] 0) (𝓝 1) := by
    simpa [div_eq_inv_mul] using (hasDerivAt_arctan 0).tendsto_slope_zero_right
  have h : Tendsto (fun u : ℝ => exp (u+c)) atBot (𝓝[>] 0) :=
    tendsto_exp_atBot_nhdsGT.comp (tendsto_atBot_add_const_right _ c tendsto_id)
  have f := (d.comp h).const_mul (4/β * exp c)
  rw [mul_one] at f
  refine f.congr' (Eventually.of_forall fun u => ?_)
  simp only [Function.comp_apply, profile, exp_add]
  field_simp

theorem rate_positive {m θ : ℝ} (hm : 0 < m) (hθ : 0 < θ) : 0 < rate m θ :=
  mul_pos hm (sinh_pos_iff.mpr hθ)

/-- Absorption ends on the left with the negative temporal exponent. -/
theorem absorption_tail {m θ : ℝ} (hm : 0 < m) (hθ : 0 < θ) (β c x : ℝ) :
    Tendsto (fun t => kink β m θ c x t / exp (decay m θ*x - rate m θ*t))
      atTop (𝓝 (4/β * exp c)) := by
  have h : Tendsto (fun t => decay m θ*x - rate m θ*t) atTop atBot := by
    simp only [sub_eq_add_neg, ← neg_mul]
    exact tendsto_atBot_add_const_left _ _ (tendsto_id.const_mul_atTop_of_neg
      (neg_neg_of_pos (rate_positive hm hθ)))
  exact (ratio β c).comp h

theorem complement (β u : ℝ) : profile β u - 2*π/β = -profile β (-u) := by
  unfold profile
  rw [exp_neg, arctan_inv_of_pos (exp_pos _)]
  ring

/-- Emission starts on the right with the positive temporal exponent. -/
theorem emission_tail {m θ : ℝ} (hm : 0 < m) (hθ : 0 < θ) (β c x : ℝ) :
    Tendsto (fun t => (kink β m θ c x t - 2*π/β) / exp (rate m θ*t - decay m θ*x))
      atBot (𝓝 (-(4/β * exp (-c)))) := by
  have h : Tendsto (fun t => rate m θ*t - decay m θ*x) atBot atBot := by
    simp only [sub_eq_add_neg]
    exact tendsto_atBot_add_const_right _ _ (tendsto_id.const_mul_atBot (rate_positive hm hθ))
  refine ((ratio β (-c)).comp h).neg.congr' (Eventually.of_forall fun t => ?_)
  simp only [Function.comp_apply, kink, phase, complement, neg_add, neg_sub, neg_div]


/-- The leading coefficients in the two limits give nonzero vectors in the
corresponding matching kernels, including the signs and position constants. -/
theorem tail_modes {m β : ℝ} (hm : 0 < m) (hβ : β ≠ 0) (θ c : ℝ) :
    mode m θ (-(rate m θ : ℂ)) (decay m θ) ((4/β * exp c : ℝ):ℂ) 0 ∧
    mode m θ (rate m θ) (decay m θ) 0 ((-(4/β * exp (-c)) : ℝ):ℂ) := by
  have h (u : ℝ) : 4/β * exp u ≠ 0 :=
    mul_ne_zero (div_ne_zero (by norm_num) hβ) (Real.exp_pos u).ne'
  rw [odd_modes hm, odd_modes hm]
  exact ⟨⟨rfl, .inl (by rw [Ne, Complex.ofReal_eq_zero]; exact h c), .inr ⟨rfl, .inr rfl⟩⟩,
    ⟨rfl, .inr (by rw [Ne, Complex.ofReal_eq_zero]; exact neg_ne_zero.mpr (h (-c))),
      .inl ⟨rfl, .inr rfl⟩⟩⟩

end Toda.Jump
