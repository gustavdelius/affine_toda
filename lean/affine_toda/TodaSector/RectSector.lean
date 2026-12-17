module

public import TodaSector.RectNumerical
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
public import Mathlib.Analysis.SpecialFunctions.Complex.Arg

/-! A half-strip sits in a right-facing sector of semi-angle π/4.
Both the numerical range and the resolvent assertion use the sign of
the heat operator in the chapter. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Complex Set
open scoped InnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
  {A : E →ₗ.[ℂ] E} {z : ℂ} {α v : ℝ}

def wedge (γ : ℝ) : Set ℂ := {w | |arg (w - γ)| ≤ Real.pi/4}

theorem quarter_angle (h : |z.im| < z.re) : |arg z| ≤ Real.pi/4 := by
  have p := (abs_nonneg _).trans_lt h
  have q := abs_lt.mp (abs_arg_lt_pi_div_two_iff.mpr (.inl p))
  rw [← Real.arctan_tan q.1 q.2,tan_arg,← Real.arctan_one,abs_le,← Real.arctan_neg,
    Real.arctan_le_arctan_iff,Real.arctan_le_arctan_iff,le_div_iff₀ p,div_le_iff₀ p,
    neg_one_mul,one_mul]
  exact abs_le.mp h.le

theorem halfStrip_subset_wedge (α v : ℝ) : halfStrip α v ⊆ wedge (α-v-1) := by
  intro w hw
  refine quarter_angle ?_
  rw [sub_im,ofReal_im,sub_zero,sub_re,ofReal_re]
  linarith [hw.1,hw.2]

theorem numerical_wedge (p : Numerical A α v) (x : A.domain) (hx : ‖(x:E)‖ = 1) :
    ⟪(x:E),-A x⟫_ℂ ∈ wedge (α-v-1) :=
  halfStrip_subset_wedge α v (p x hx)

theorem outside_wedge [CompleteSpace E] (p : Numerical A α v) (l : Left A)
    (hz : z ∉ wedge (α-v-1)) : -z ∈ A.resolventSet :=
  outside_halfStrip p l (fun h => hz (halfStrip_subset_wedge α v h))

end Toda.Sector
