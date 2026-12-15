module

public import TodaResolvent.RegularShape
public import TodaFluctuation.CyclicTranslation

/-! The incoming wave coincides with a decaying outgoing wave at a
regular cyclic zero. The translation mode uses cancellation of a
constant coefficient in the affine root sum. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Complex Filter Topology Toda.Cyclic Toda.Classical ZMod AddChar
variable {h : ℕ} [NeZero h] {m : ℝ} {a b : ZMod h} {ξ z : ℂ}

theorem W_eq (m : ℝ) (a b : ZMod h) (ξ : ℂ)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (j : ZMod h) (x : ℝ) :
    W m a b ξ j x = exp (particleMass m a * (x:ℂ) + ξ) * U m a (a+b) ξ j x := by
  have e (i : ZMod h) : wave b i - base m a b ξ i x =
      exp (particleMass m a * (x:ℂ) + ξ) * base m a (a+b) ξ i x := by
    have w : wave (a+b) i = wave a i * wave b i := by
      simp only [wave,add_mul,map_add_eq_mul]
    unfold base
    rw [w]
    have n := reg i x
    field_simp
    simp [single,tau,pulse]
    ring
  simp only [W,U,channel,Probe.reconstruct,Pi.sub_apply,mul_sub,← e]
  ring

theorem out_info (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (t : ClosedAt m b z)
    (p : -rate m b z = pole m a b) :
    AnalyticAt ℂ (Y m a b) z ∧ Y m a b z = 0 ∧ -rate m b z ≠ κ m a b := by
  have ne : -rate m b z ≠ κ m a b := by
    rw [p]
    exact fun e => (gap_positive m a b hm ha hb).ne (ofReal_injective e)
  have f := (rate_info t).1.neg
  exact ⟨(f.sub analyticAt_const).div (f.sub analyticAt_const) (sub_ne_zero.mpr ne),
    by simp [Y,p],ne⟩

structure Match (m : ℝ) (a b c : ZMod h) (ξ z l : ℂ) : Prop where
  source : ClosedAt m b z
  dest : ClosedAt m c z
  zero : rate m b z = κ m a b
  pole_eq : -rate m c z = pole m a c
  same : ∀ j x, incoming m a b ξ z j x = l * outgoing m a c ξ z j x

theorem match_bound (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hab : b ≠ a)
    (hk : 0 < κ m a b) (pos : 0 < signTest a b) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    Match m a b (b-a) ξ (energy m a b) (exp (-ξ)) := by
  obtain ⟨t,e⟩ := at_zero hk
  obtain ⟨v,p⟩ := partner hm pos
  refine ⟨t,v,e,p,?_⟩
  intro j x
  have x₀ := (X_zero hm ha hb t e).2.1
  have y₀ := (out_info hm ha (sub_ne_zero.mpr hab) v p).2.1
  simp only [incoming,outgoing,profile,x₀,y₀,zero_mul,one_mul,add_zero,zero_add,e,p,
    W_eq _ _ _ _ reg,add_sub_cancel,(complementary m a b).1,ofReal_sub]
  rw [← mul_assoc, ← exp_add, ← mul_assoc, ← exp_add]
  congr 2
  ring

theorem match_self (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    Match m a a (-a) ξ 0 (-exp (-ξ-ξ)) := by
  have pos := particle_positive ha hm
  have t : ClosedAt m a 0 := ⟨_,pos,by ring⟩
  have v : ClosedAt m (-a) 0 := ⟨_,pos,by rw [conjugate_mass,sub_self]⟩
  have r : rate m a 0 = particleMass m a := by
    simpa only [(self_zero m a).1,(self_zero m a).2,ofReal_zero] using
      (at_zero ((self_zero m a).1.symm ▸ pos : 0 < κ m a a)).2
  have e : rate m a 0 = κ m a a := by rw [r,(self_zero m a).1]
  have p : -rate m (-a) 0 = pole m a (-a) := by
    have c := conjugate_zero m a (-a) (neg_ne_zero.mpr ha)
    rw [neg_neg,(self_zero m a).1] at c
    rw [rate,conjugate_mass]
    change -rate m a 0 = _
    rw [r,c]
    simp
  refine ⟨t,v,e,p,?_⟩
  intro j x
  have x₀ := (X_zero hm ha ha t e).2.1
  have y₀ := (out_info hm ha (neg_ne_zero.mpr ha) v p).2.1
  have d := W_eq m a 0 ξ reg j x
  rw [W,show channel (0:ZMod h) j = 0 by simp [channel,wave],zero_sub,add_zero] at d
  have s : rate m (-a) 0 = particleMass m a := by rw [rate,conjugate_mass]; exact r
  simp only [incoming,outgoing,profile,x₀,y₀,zero_mul,one_mul,add_zero,zero_add,s,r,
    W_eq _ _ _ _ reg,add_neg_cancel]
  set u := U m a 0 ξ j x
  have r₁ : exp ((particleMass m a:ℂ)*x) * U m a a ξ j x = -(exp (-ξ) * u) := by
    have md := congrArg (fun y => exp (-ξ) * y) d
    rw [← mul_assoc, ← exp_add, show -ξ + (particleMass m a * (x:ℂ) + ξ) = particleMass m a * (x:ℂ) by ring] at md
    exact (neg_eq_iff_eq_neg.mp (by rw [← md, mul_neg, neg_neg]))
  rw [r₁, neg_mul, ← mul_assoc, ← mul_assoc, ← exp_add, ← exp_add]
  congr 3
  ring

end Toda.Regular
