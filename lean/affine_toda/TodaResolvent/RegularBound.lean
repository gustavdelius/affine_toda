module

public import TodaResolvent.RegularLimit

/-! Hypothesis R for simple cyclic bound states, the translation mode and
regular closed channels with nonzero transmission. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Filter Topology MeasureTheory Complex Toda.Domain Toda.HalfPlane Toda.Probe
open Toda.Cyclic (single channel κ pole gap_positive signTest energy)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z l : ℂ}

theorem matched (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (e : Match m a b c ξ z l) :
    Nonempty (Data m a b ξ z 1) := by
  obtain ⟨ax,_,dx,ox⟩ := X_zero hm ha hb e.source e.zero
  have ay := (out_info hm ha hc e.dest e.pole_eq).1
  have ne : rate m b z ≠ pole m a b := by
    rw [e.zero]
    exact fun t => (gap_positive m a b hm ha hb).ne (ofReal_injective t.symm)
  refine assemble hm ha hb reg e.source ne ax (by simpa using ox) (growing m a b c ξ l z)
    ?_ (growing_sol hm ha hb hc reg e) (normalized hm ha hb hc e) (remainder hm ha hb hc reg e)
  intro i x
  exact divide_analytic ax dx i x
    ((profile_an m a b ξ i x (rate_info e.source).1 analyticAt_const ax).sub
      ((analyticAt_const (v := l)).mul
        (profile_an m a c ξ i x (rate_info e.dest).1.neg ay analyticAt_const)))

theorem bound (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hab : b ≠ a)
    (hk : 0 < κ m a b) (pos : 0 < signTest a b) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    Nonempty (Data m a b ξ (energy m a b) 1) :=
  matched hm ha hb (sub_ne_zero.mpr hab) reg (match_bound hm ha hb hab hk pos reg)

theorem translation (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    Nonempty (Data m a a ξ 0 1) :=
  matched hm ha ha (neg_ne_zero.mpr ha) reg (match_self hm ha reg)

theorem ordinary (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (t : ClosedAt m b z) (np : rate m b z ≠ pole m a b) (nk : rate m b z ≠ κ m a b) :
    Nonempty (Data m a b ξ z 0) := by
  have ak := (rate_info t).1
  have ax : AnalyticAt ℂ (X m a b) z :=
    (ak.sub analyticAt_const).div (ak.sub analyticAt_const) (sub_ne_zero.mpr np)
  have nx : X m a b z ≠ 0 := div_ne_zero (sub_ne_zero.mpr nk) (sub_ne_zero.mpr np)
  refine assemble hm ha hb reg t np ax (by simpa using ax.analyticOrderAt_eq_zero.mpr nx)
    (fun w => (X m a b w)⁻¹ • incoming m a b ξ w) ?_ ?_ ?_ ?_
  · intro i x
    exact (ax.inv nx).mul (profile_an m a b ξ i x ak analyticAt_const ax)
  · filter_upwards [ak.continuousAt.eventually_ne np] with w hw
    exact scale_sol (profile_smooth _ _ _ _ reg _ _ _)
      (wave_sol hm ha hb reg w _ (dispersion m b w) hw) _
  · filter_upwards [ax.continuousAt.eventually_ne nx] with w hw
    intro j
    have p := (limits hm ha b ξ w j).2.const_mul (X m a b w)⁻¹
    rw [inv_mul_cancel_left₀ hw] at p
    apply p.congr'
    filter_upwards with x
    simp only [direction,Pi.smul_apply,smul_eq_mul,mul_left_comm]
  · intro i
    refine ⟨fun _ => 0,analyticAt_const,?_⟩
    filter_upwards [nz_off a t] with w hw
    filter_upwards [Lp.coeFn_zero ℂ 2 rightMeasure] with x hx
    simp only [hx,Pi.zero_apply,Pi.smul_apply,smul_eq_mul,mul_inv_cancel_left₀ hw,sub_self]

end Toda.Regular
