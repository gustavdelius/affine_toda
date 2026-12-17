module

public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Analysis.Complex.RealDeriv
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring

/-! A scalar ODE estimate on a left half-line. The integrating factor is
anchored at the end where the solution is to be estimated. -/
@[expose] public section
noncomputable section
namespace Toda.Control
open Complex Filter Topology Set

variable {u : ℝ → ℂ} {κ : ℂ} {M d b : ℝ}

private theorem contract {t y : ℝ} (h : κ.re * (t-y) ≤ 0) :
    ‖exp (κ * ((t:ℂ)-y))‖ ≤ 1 := by
  rw [norm_exp, Real.exp_le_one_iff, ← ofReal_sub, mul_re, ofReal_im,
    mul_zero, sub_zero, ofReal_re]
  exact h

private theorem estimate (hm : 0 ≤ M) (hd : 0 < d)
    (df : ∀ x ≤ b, DifferentiableAt ℝ u x)
    (e : ∀ x ≤ b, ‖deriv u x - κ * u x‖ ≤ M * Real.exp (d*x))
    (l r t : ℝ) (hl : l ≤ r) (hr : r ≤ b) (hk : ∀ y ∈ Icc l r, κ.re * (t-y) ≤ 0) :
    ‖exp (κ * ((t:ℂ)-r)) * u r - exp (κ * ((t:ℂ)-l)) * u l‖ ≤ M / d * Real.exp (d*r) := by
  let F := fun y : ℝ => exp (κ * ((t:ℂ)-y))
  let g := fun y => F y * u y - F l * u l
  let g' := fun y => F y * (deriv u y - κ * u y)
  let B := fun y => M / d * Real.exp (d*y)
  let B' := fun y => M * Real.exp (d*y)
  have D (y : ℝ) (hy : y ≤ b) : HasDerivAt g (g' y) y := by
    have A := (((hasDerivAt_id' y).ofReal_comp.const_sub (t:ℂ)).const_mul κ).cexp
    refine ((A.mul (df y hy).hasDerivAt).sub_const (F l * u l)).congr_deriv ?_
    simp only [g', F, ofReal_one]
    ring
  have C (y : ℝ) : HasDerivAt B (B' y) y := by
    refine (((hasDerivAt_id' y).const_mul d).exp.const_mul (M / d)).congr_deriv ?_
    unfold B'
    field_simp
  have H : ‖g l‖ ≤ B l := by
    simp only [g, sub_self, norm_zero, B]
    exact mul_nonneg (div_nonneg hm hd.le) (Real.exp_pos _).le
  have L (y) (hy : y ∈ Ico l r) : ‖g' y‖ ≤ B' y := by
    rw [show g' y = F y * (deriv u y - κ * u y) by rfl, norm_mul]
    exact (mul_le_of_le_one_left (norm_nonneg _) (contract (hk y ⟨hy.1,hy.2.le⟩))).trans
      (e y (hy.2.le.trans hr))
  exact image_norm_le_of_norm_deriv_right_le_deriv_boundary
    (fun y hy => (D y (hy.2.trans hr)).continuousAt.continuousWithinAt)
    (fun y hy => (D y (hy.2.le.trans hr)).hasDerivWithinAt) H C L (right_mem_Icc.mpr hl)

/-- It suffices to have decay along a nontrivial filter refining atBot,
for example the cofinite filter of the left half-line measure. -/
theorem forward_filter {F : Filter ℝ} [NeBot F] (hF : F ≤ atBot)
    (hm : 0 ≤ M) (hd : 0 < d)
    (df : ∀ x ≤ b, DifferentiableAt ℝ u x)
    (e : ∀ x ≤ b, ‖deriv u x - κ * u x‖ ≤ M * Real.exp (d*x))
    (hk : κ.re ≤ 0) (h : Tendsto u F (𝓝 0)) (x : ℝ) (hx : x ≤ b) :
    ‖u x‖ ≤ M / d * Real.exp (d*x) := by
  have t := h.norm.const_add (M / d * Real.exp (d*x))
  rw [norm_zero, add_zero] at t
  apply ge_of_tendsto t
  filter_upwards [hF (Iic_mem_atBot x)] with l hl
  have k (y : ℝ) (hy : y ∈ Icc l x) := mul_nonpos_of_nonpos_of_nonneg hk (sub_nonneg.mpr hy.2)
  have E := estimate hm hd df e l x x hl hx k
  rw [sub_self, mul_zero, exp_zero, one_mul] at E
  have f := contract (k l (left_mem_Icc.mpr hl))
  refine (norm_le_norm_sub_add _ _).trans (add_le_add E ?_)
  rw [norm_mul]
  exact mul_le_of_le_one_left (norm_nonneg _) f

theorem forward (hm : 0 ≤ M) (hd : 0 < d)
    (df : ∀ x ≤ b, DifferentiableAt ℝ u x)
    (e : ∀ x ≤ b, ‖deriv u x - κ * u x‖ ≤ M * Real.exp (d*x))
    (hk : κ.re ≤ 0) (h : Tendsto u atBot (𝓝 0)) (x : ℝ) (hx : x ≤ b) :
    ‖u x‖ ≤ M / d * Real.exp (d*x) := by
  exact forward_filter le_rfl hm hd df e hk h x hx

theorem backward (hm : 0 ≤ M) (hd : 0 < d)
    (df : ∀ x ≤ b, DifferentiableAt ℝ u x)
    (e : ∀ x ≤ b, ‖deriv u x - κ * u x‖ ≤ M * Real.exp (d*x))
    (hk : 0 ≤ κ.re) (h : u b = 0) (x : ℝ) (hx : x ≤ b) :
    ‖u x‖ ≤ M / d * Real.exp (d*b) := by
  have E := estimate hm hd df e x b x hx le_rfl
    (fun _ hy => mul_nonpos_of_nonneg_of_nonpos hk (sub_nonpos.mpr hy.1))
  simpa only [h, mul_zero, sub_self, exp_zero, one_mul, zero_sub, norm_neg] using E

/-- Factor the second-order equation. At a purely imaginary rate the
left limit supplies both boundary conditions, even at the threshold. -/
theorem second {f : ℝ → ℂ} (hm : 0 ≤ M) (hd : 0 < d)
    (df : ∀ x, DifferentiableAt ℝ f x) (dg : ∀ x, DifferentiableAt ℝ (deriv f) x)
    (e : ∀ x ≤ b, ‖deriv (deriv f) x - κ^2 * f x‖ ≤ M * Real.exp (d*x))
    (hk : 0 ≤ κ.re) (h : 0 < κ.re → f b = 0)
    (l : Tendsto f atBot (𝓝 0)) (l' : Tendsto (deriv f) atBot (𝓝 0))
    (x : ℝ) (hx : x ≤ b) : ‖f x‖ ≤ M / d / d * Real.exp (d*b) := by
  let v := fun y => deriv f y - κ * f y
  have D (y) : HasDerivAt v (deriv (deriv f) y - κ * deriv f y) y :=
    (dg y).hasDerivAt.sub ((df y).hasDerivAt.const_mul κ)
  have E (y) (hy : y ≤ b) : ‖deriv v y - (-κ) * v y‖ ≤ M * Real.exp (d*y) := by
    rw [(D y).deriv, show deriv (deriv f) y - κ * deriv f y - (-κ) * v y =
        deriv (deriv f) y - κ^2 * f y by unfold v; ring]
    exact e y hy
  have lv : Tendsto v atBot (𝓝 0) := by
    simpa only [mul_zero, sub_zero] using l'.sub (l.const_mul κ)
  have V := forward hm hd (fun y _ => (D y).differentiableAt) E
    (by rw [neg_re]; exact neg_nonpos.mpr hk) lv
  have hM := div_nonneg hm hd.le
  rcases hk.eq_or_lt with z|p
  · have L := forward hM hd (fun y _ => df y) V z.ge l x hx
    exact L.trans (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr
      (mul_le_mul_of_nonneg_left hx hd.le)) (div_nonneg hM hd.le))
  · exact backward hM hd (fun y _ => df y) V hk (h p) x hx

end Toda.Control
