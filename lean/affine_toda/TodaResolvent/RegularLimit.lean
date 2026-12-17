module

public import TodaResolvent.RegularNumerator
public import TodaResolvent.AnalyticCenter

/-! Normalization at infinity for the entire local family, including
the removable point where the leading coefficient is differentiated. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Filter Topology MeasureTheory Complex Toda.Domain Toda.HalfPlane Toda.Probe
open Toda.Cyclic (single channel κ pole gap_positive signTest energy)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z l : ℂ}

theorem vanish (hm : 0 < m) (ha : a ≠ 0) (ξ w : ℂ) (j : ZMod h)
    (p : 0 < (rate m b w).re) (q : 0 < (rate m c w).re) :
    Tendsto (direction (rate m b w) (outgoing m a c ξ w) j) atTop (𝓝 0) := by
  have hneg : (-rate m b w + -rate m c w).re < 0 := by simp only [add_re, neg_re]; linarith
  have d : Tendsto (fun x : ℝ => exp ((-rate m b w + -rate m c w)*x)) atTop (𝓝 0) := by
    simpa [Complex.tendsto_exp_nhds_zero_iff] using tendsto_const_nhds.neg_mul_atTop hneg tendsto_id
  have t := d.mul (((right_U m a c ξ j hm ha).const_mul (Y m a c w)).add
    (right_W m a c ξ j hm ha))
  rw [zero_mul] at t
  apply t.congr'
  filter_upwards with x
  rw [direction,outgoing,profile,add_mul,exp_add,mul_assoc,one_mul]

theorem normalized (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (e : Match m a b c ξ z l) :
    ∀ᶠ w in 𝓝 z, ∀ j, Tendsto (direction (rate m b w) (growing m a b c ξ l z w) j)
      atTop (𝓝 (channel b j)) := by
  obtain ⟨_,hx,dx,_⟩ := X_zero hm ha hb e.source e.zero
  obtain ⟨ab,p,_⟩ := rate_info e.source
  obtain ⟨ac,q,_⟩ := rate_info e.dest
  have ne := nz_off a e.source
  rw [eventually_nhdsWithin_iff] at ne
  filter_upwards [ne,((continuous_re.tendsto _).comp ab.continuousAt).eventually (lt_mem_nhds p),
    ((continuous_re.tendsto _).comp ac.continuousAt).eventually (lt_mem_nhds q)] with w nw pw qw
  intro j
  by_cases hw : w = z
  · subst w
    have t := (HalfPlane.center hm ha hb hc e j).div_const (deriv (X m a b) z)
    rw [mul_div_cancel_left₀ _ dx] at t
    apply t.congr'
    filter_upwards with x
    rw [direction,growing,divide,dslope_same,dslope_same,← mul_div_assoc]
    rfl
  · have n := nw hw
    have t := (((limits hm ha b ξ w j).2.sub ((vanish (b := b) (c := c) hm ha ξ w j pw qw).const_mul l))).const_mul
      (X m a b w)⁻¹
    rw [mul_zero,sub_zero,inv_mul_cancel_left₀ n] at t
    rw [growing,divide_off (cancel e) hx hw]
    apply t.congr'
    filter_upwards with x
    simp only [direction,numerator,Pi.smul_apply,smul_eq_mul,Pi.sub_apply]
    ring

end Toda.Regular
