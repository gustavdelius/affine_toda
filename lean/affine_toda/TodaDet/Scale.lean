module

public import TodaDet.Bounds

/-! Split the decay between the two variables and remove the common
exponential slope R. All factors are bounded when the rates are close. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory Complex
open Toda.CyclicLimit (Particle sheet first second)
open Toda.Classical (particleMass particle_positive)
open Toda.ProfileDet (u y f)
variable {h : ℕ} [NeZero h] {m d R : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

def g (d R x : ℝ) := exp (↑(-R*x - d/4*|x|) : ℂ)
def j (d R x : ℝ) := exp (↑(R*x - d/4*|x|) : ℂ)

def front (d R r x : ℝ) := g d R x * exp ((r:ℂ)*x)
def back (d R r x : ℝ) := j d R x * exp (-(r:ℂ)*x)

def tri (d R r x t : ℝ) := g d R x *
  (Pais.green r x t - exp ((r:ℂ)*x) * (exp (-(r:ℂ)*t) / (2*r))) * j d R t

theorem cancel (d R x : ℝ) : g d R x * j d R x = Physical.density (d/2) x := by
  rw [g,j,← exp_add,← ofReal_add,Physical.density,ofReal_exp]
  congr 2
  ring

theorem front_bound {r : ℝ} (a : |r-R| ≤ d/4) : BC (front d R r) := by
  refine ⟨by unfold front g; fun_prop,1,zero_le_one,fun x => ?_⟩
  rw [front,g,← exp_add,← ofReal_mul,← ofReal_add,norm_exp,ofReal_re,Real.exp_le_one_iff]
  have e := mul_le_mul_of_nonneg_right a (abs_nonneg x)
  rw [← abs_mul] at e
  linarith [(le_abs_self _).trans e]

theorem back_bound {r : ℝ} (a : |r-R| ≤ d/4) : BC (back d R r) := by
  refine ⟨by unfold back j; fun_prop,1,zero_le_one,fun x => ?_⟩
  rw [back,j,← exp_add,← ofReal_neg,← ofReal_mul,← ofReal_add,norm_exp,ofReal_re,Real.exp_le_one_iff]
  have e := mul_le_mul_of_nonneg_right a (abs_nonneg x)
  rw [← abs_mul] at e
  linarith [(neg_le_abs _).trans e]

theorem strict (d R r : ℝ) {x t : ℝ} (le : x ≤ t) : tri d R r x t = 0 := by
  rw [tri,Pais.split_green _ _ _ le,sub_self,mul_zero,zero_mul]

theorem tri_bound {r : ℝ} (a : |r-R| ≤ d/4) (p : 0 < r) :
    BC (fun t : ℝ × ℝ => tri d R r t.1 t.2) := by
  obtain ⟨B,b,f⟩ := (front_bound a).bound
  obtain ⟨D,q,l⟩ := (back_bound a).bound
  refine ⟨by unfold tri g j Pais.green; fun_prop, B * D * 2 / ‖2*(r:ℂ)‖,
    by positivity,?_⟩
  rintro ⟨x,t⟩
  change ‖tri d R r x t‖ ≤ _
  rcases le_total x t with h|h
  · rw [strict _ _ _ h,norm_zero]
    positivity
  have e : tri d R r x t =
      front d R r x * back d R r t * (exp (-2*(r:ℂ)*(x-t)) - 1) / (2*r) := by
    have u : exp ((r:ℂ)*x) * exp (-(r:ℂ)*t) * exp (-2*(r:ℂ)*(x-t)) =
        exp (-(r:ℂ)*↑|x-t|) := by
      rw [abs_of_nonneg (sub_nonneg.mpr h),ofReal_sub,← exp_add,← exp_add]
      congr 1
      ring
    rw [tri,front,back,Pais.green,← u]
    ring
  rw [e,norm_div,norm_mul,norm_mul]
  refine div_le_div_of_nonneg_right (mul_le_mul (mul_le_mul (f x) (l t) (norm_nonneg _) b)
    ?_ (norm_nonneg _) (mul_nonneg b q)) (norm_nonneg _)
  refine (norm_sub_le _ _).trans ?_
  rw [norm_one,norm_exp,← ofReal_sub,← ofReal_ofNat,← ofReal_neg,← ofReal_mul,← ofReal_mul,ofReal_re]
  linarith [Real.exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg
    (show -2*r ≤ 0 by linarith) (sub_nonneg.mpr h))]

end Toda.Det
