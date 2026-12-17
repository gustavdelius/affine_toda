module

public import TodaResolvent.RegularFamily

/-! A removable quotient, formed from the two matched solutions of the same
equation. Away from the common zero its right remainder is an outgoing wave. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Filter Topology MeasureTheory Complex Toda.Domain Toda.HalfPlane Toda.Probe
open Toda.Cyclic (single channel κ pole gap_positive signTest energy)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z l : ℂ}

def numerator (m : ℝ) (a b c : ZMod h) (ξ l w : ℂ) : Profile h :=
  incoming m a b ξ w - l • outgoing m a c ξ w

def growing (m : ℝ) (a b c : ZMod h) (ξ l z : ℂ) :=
  divide (numerator m a b c ξ l) (X m a b) z

theorem cancel (e : Match m a b c ξ z l) : numerator m a b c ξ l z = 0 := by
  funext i x
  simp only [numerator,Pi.sub_apply,Pi.smul_apply,smul_eq_mul,e.same,sub_self,Pi.zero_apply]

theorem growing_sol (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (e : Match m a b c ξ z l) :
    ∀ᶠ w in 𝓝 z, op (matrix m a ξ) w (growing m a b c ξ l z w) = 0 := by
  obtain ⟨ax,hx,_⟩ := X_zero hm ha hb e.source e.zero
  have ay := (out_info hm ha hc e.dest e.pole_eq).1
  refine divide_sol (cancel e) hx ?_ ?_
  · intro i
    have u := profile_expr m a b ξ i reg (rate_info e.source).1
      (analyticAt_const (v := (1:ℂ))) ax
    have v := profile_expr m a c ξ i reg (rate_info e.dest).1.neg ay
      (analyticAt_const (v := (1:ℂ)))
    have t := u.add ((Expr.amp (analyticAt_const (v := -l))).mul v)
    convert t using 1
    funext w x
    simp only [numerator,Pi.sub_apply,Pi.smul_apply,smul_eq_mul,Pi.add_apply,Pi.mul_apply,
      neg_mul,sub_eq_add_neg,incoming,outgoing,Pi.neg_apply]
  · filter_upwards [rate_ne e.source (pole m a b),rate_ne e.dest (-pole m a c),
      rate_ne e.dest (-κ m a c)] with w np nq nk
    have v := outgoing_sol hm ha hc reg w (fun h => nq (neg_eq_iff_eq_neg.mp h))
      (fun h => nk (neg_eq_iff_eq_neg.mp h))
    have sv : ∀ i, Smooth (outgoing m a c ξ w i) := profile_smooth _ _ _ _ reg _ _ _
    exact difference (profile_smooth _ _ _ _ reg _ _ _)
      (fun i => smooth_mul (smooth_const l) (sv i))
      (wave_sol hm ha hb reg w _ (dispersion m b w) np) (scale_sol sv v l)

omit [NeZero h] in
theorem nz_off (a : ZMod h) (t : ClosedAt m b z) :
    ∀ᶠ w in 𝓝[≠] z, X m a b w ≠ 0 := by
  filter_upwards [rate_ne t (κ m a b),rate_ne t (pole m a b)] with w u v
  exact div_ne_zero (sub_ne_zero.mpr u) (sub_ne_zero.mpr v)

theorem remainder (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (e : Match m a b c ξ z l) (i : ZMod h) :
    ∃ F : ℂ → Lp ℂ 2 rightMeasure, AnalyticAt ℂ F z ∧
      ∀ᶠ w in 𝓝[≠] z, ∀ᵐ x ∂rightMeasure,
        F w x = incoming m a b ξ w i x - X m a b w * growing m a b c ξ l z w i x := by
  obtain ⟨ak,p,_⟩ := rate_info e.dest
  obtain ⟨F,af,hf⟩ := right_profile m a c ξ i hm ha reg ak.neg
    (by simpa using p) (out_info hm ha hc e.dest e.pole_eq).1 (analyticAt_const (v := (1:ℂ)))
  refine ⟨fun w => l • F w,(analyticAt_const (v := l)).smul af,?_⟩
  filter_upwards [self_mem_nhdsWithin,nz_off a e.source,hf.filter_mono nhdsWithin_le_nhds]
    with w hw nw hF
  rw [growing,divide_off (cancel e) (X_zero hm ha hb e.source e.zero).2.1 hw]
  filter_upwards [hF,Lp.coeFn_smul l (F w)] with x xf xl
  simp only [xl,xf,Pi.smul_apply,smul_eq_mul,mul_inv_cancel_left₀ nw,numerator,
    Pi.sub_apply,sub_sub_cancel,outgoing,Pi.neg_apply]

end Toda.Regular
