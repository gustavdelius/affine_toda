module

public import TodaResolvent.RegularData

/-! Parameterize at a real energy z with positive closed rate p.
At a regular zero a complementary closed channel has its pole on the
opposite sheet. The translation mode uses the conjugate channel. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Complex Filter Topology Toda.Cyclic Toda.Classical

variable {h : ℕ} [NeZero h] {m : ℝ} {a b : ZMod h} {z : ℂ}

structure ClosedAt (m : ℝ) (b : ZMod h) (z : ℂ) : Prop where
  witness : ∃ p : ℝ, 0 < p ∧ z = (particleMass m b:ℂ)^2 - (p:ℂ)^2

omit [NeZero h] in
theorem rate_info (t : ClosedAt m b z) :
    AnalyticAt ℂ (rate m b) z ∧ 0 < (rate m b z).re ∧ deriv (rate m b) z ≠ 0 := by
  obtain ⟨p,hp,rfl⟩ := t.witness
  have s : ((particleMass m b:ℂ)^2 - ((particleMass m b:ℂ)^2 - (p:ℂ)^2)) ∈ slitPlane := by
    rw [sub_sub_cancel, ← ofReal_pow, ofReal_mem_slitPlane]
    positivity
  refine ⟨(analyticAt_const.sub analyticAt_id).cpow analyticAt_const s, ?_, ?_⟩
  · rw [rate,Folded.kappa_at hp,ofReal_re]; exact hp
  · rw [rate,(Folded.kappa_deriv hp _).deriv]
    exact neg_ne_zero.mpr (inv_ne_zero (mul_ne_zero two_ne_zero (ofReal_ne_zero.mpr hp.ne')))

omit [NeZero h] in
theorem dispersion (m : ℝ) (b : ZMod h) (w : ℂ) :
    (particleMass m b:ℂ)^2 - rate m b w ^ 2 = w :=
  Pair.kappa_square _ _

omit [NeZero h] in
theorem rate_ne (t : ClosedAt m b z) (u : ℂ) :
    ∀ᶠ w in 𝓝[≠] z, rate m b w ≠ u := by
  by_cases e : rate m b z = u
  · filter_upwards [self_mem_nhdsWithin] with w hw
    intro k
    apply (show w ≠ z from hw)
    exact (dispersion m b w).symm.trans (by rw [k, ← e, dispersion])
  exact ((rate_info t).1.continuousAt.eventually_ne e).filter_mono nhdsWithin_le_nhds

theorem X_zero (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (t : ClosedAt m b z)
    (e : rate m b z = κ m a b) :
    AnalyticAt ℂ (X m a b) z ∧ X m a b z = 0 ∧ deriv (X m a b) z ≠ 0 ∧
    analyticOrderAt (X m a b) z = 1 := by
  have gap : rate m b z - pole m a b ≠ 0 := by
    rw [e, ← ofReal_sub]
    exact ofReal_ne_zero.mpr (sub_pos.mpr (gap_positive m a b hm ha hb)).ne'
  obtain ⟨s,_,d⟩ := rate_info t
  have an : AnalyticAt ℂ (X m a b) z :=
    (s.sub analyticAt_const).div (s.sub analyticAt_const) gap
  have x : X m a b z = 0 := by simp [X,e]
  have k := s.differentiableAt.hasDerivAt
  have f := (k.sub_const (κ m a b:ℂ)).fun_div (k.sub_const (pole m a b:ℂ)) gap
  have nz : deriv (X m a b) z ≠ 0 := by
    unfold X
    rw [f.deriv, show rate m b z - κ m a b = 0 from sub_eq_zero.mpr e, zero_mul, sub_zero]
    exact div_ne_zero (mul_ne_zero d gap) (pow_ne_zero _ gap)
  exact ⟨an,x,nz,an.analyticOrderAt_eq_one_of_zero_deriv_ne_zero x nz⟩

omit [NeZero h] in
theorem at_zero (hk : 0 < κ m a b) :
    ClosedAt m b (energy m a b) ∧ rate m b (energy m a b) = κ m a b := by
  simp only [energy, ofReal_sub, ofReal_pow]
  exact ⟨⟨_,hk,rfl⟩,Folded.kappa_at hk _⟩

theorem partner (hm : 0 < m) (pos : 0 < signTest a b) :
    ClosedAt m (b-a) (energy m a b) ∧
      -rate m (b-a) (energy m a b) = pole m a (b-a) := by
  obtain ⟨e,f⟩ := complementary m a b
  have lt : pole m a (b-a) < 0 := by
    rw [e,gap]
    exact mul_neg_of_neg_of_pos (by linarith) pos
  rw [← f,ofReal_sub,ofReal_pow,ofReal_pow]
  have k := Folded.kappa_at (neg_pos.mpr lt) (particleMass m (b-a))
  rw [ofReal_neg,neg_sq] at k
  exact ⟨⟨_,neg_pos.mpr lt,by rw [ofReal_neg,neg_sq]⟩,neg_eq_iff_eq_neg.mpr k⟩

end Toda.Regular
