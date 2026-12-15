module

public import TodaResolvent.RegularDivide

/-! Normalize the pole column at the right end. At the collision its
value is a scalar multiple of the ordinary zero column. -/
@[expose] public section
noncomputable section
namespace Toda.Collision
open Complex Filter Topology Toda.Regular Toda.Domain Toda.HalfPlane Toda.Probe
open Toda.Cyclic (single κ pole gap_positive)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

def reciprocal (m : ℝ) (a c : ZMod h) (w : ℂ) :=
  (rate m c w - pole m a c) / (rate m c w - κ m a c)

def right (m : ℝ) (a c : ZMod h) (ξ w : ℂ) :=
  profile m a c ξ (rate m c w) (reciprocal m a c w) 1

def diff (m : ℝ) (a b c : ZMod h) (ξ w : ℂ) : Profile h :=
  right m a c ξ w - exp ξ • incoming m a b ξ w

theorem reciprocal_info (hm : 0 < m) (ha : a ≠ 0) (hc : c ≠ 0) (tc : ClosedAt m c z)
    (pc : rate m c z = pole m a c) :
    AnalyticAt ℂ (reciprocal m a c) z ∧ reciprocal m a c z = 0 ∧
      deriv (reciprocal m a c) z ≠ 0 := by
  have gap : rate m c z - κ m a c ≠ 0 := by
    rw [pc, ← ofReal_sub]
    exact ofReal_ne_zero.mpr (sub_neg.mpr (gap_positive m a c hm ha hc)).ne
  obtain ⟨s,_,d⟩ := rate_info tc
  have an : AnalyticAt ℂ (reciprocal m a c) z :=
    (s.sub analyticAt_const).div (s.sub analyticAt_const) gap
  refine ⟨an,by simp [reciprocal,pc],?_⟩
  have k := s.differentiableAt.hasDerivAt
  have f := (k.sub_const (pole m a c:ℂ)).fun_div (k.sub_const (κ m a c:ℂ)) gap
  unfold reciprocal
  rw [f.deriv, show rate m c z - pole m a c = 0 from sub_eq_zero.mpr pc,
    zero_mul, sub_zero]
  exact div_ne_zero (mul_ne_zero d gap) (pow_ne_zero _ gap)

theorem match_exp (reg : ∀ j x, single m a ξ j x ≠ 0) (hbc : b = a+c)
    (pc : rate m c z = pole m a c) (zb : rate m b z = κ m a b) (j : ZMod h) (x : ℝ) :
    exp ξ * exp (rate m b z*x) * U m a b ξ j x = exp (rate m c z*x) * W m a c ξ j x := by
  have p := (Cyclic.complementary m a b).1
  rw [show b-a = c by rw [hbc,add_sub_cancel_left]] at p
  rw [W_eq _ _ _ _ reg,← hbc,pc,zb,p,ofReal_sub,← mul_assoc,← exp_add,← exp_add]
  congr 2
  ring

theorem cancel (reg : ∀ j x, single m a ξ j x ≠ 0) (hbc : b = a+c)
    (pc : rate m c z = pole m a c) (zb : rate m b z = κ m a b) :
    diff m a b c ξ z = 0 := by
  have x₀ : Regular.X m a b z = 0 := by simp [Regular.X,zb]
  have r₀ : reciprocal m a c z = 0 := by simp [reciprocal,pc]
  funext j x
  simp only [diff,Pi.sub_apply,Pi.smul_apply,smul_eq_mul,Pi.zero_apply,right,incoming,
    profile,x₀,r₀,one_mul,zero_mul,zero_add,add_zero,sub_eq_zero]
  rw [← mul_assoc,match_exp reg hbc pc zb]

end Toda.Collision
