module

public import TodaNet.PairBase

/-! Pair each pole with its unique cancelled zero. The channel exchange
is an involution, including when several pairs share their energy. -/
@[expose] public section
noncomputable section
namespace Toda.PairNet
open Toda.CyclicLimit Toda.Classical Complex
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {z : ℂ} {i : Particle h}

omit [NeZero h] in
theorem energy_of_rate {r : ℝ} (e : Regular.rate m i.val z = r) :
    z = ↑(particleMass m i.val ^ 2 - r ^ 2 : ℝ) := by
  rw [← Regular.dispersion m i.val z,e,ofReal_sub,ofReal_pow,ofReal_pow]

omit [NeZero h] in
theorem rate_of_energy {r : ℝ} {b : ZMod h} (p : 0 < r)
    (e : z = ↑(particleMass m b ^ 2 - r ^ 2 : ℝ)) :
    Regular.rate m b z = r := by
  rw [e,ofReal_sub,ofReal_pow,ofReal_pow,Regular.rate,Folded.kappa_at p]

theorem swap_pole (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m) (p : pole m a z i) :
    (swap m a z i).val = a + i.val ∧ lost m a z (swap m a z i) := by
  have hp := positive hs i
  unfold pole at p
  rw [p,ofReal_re] at hp
  obtain ⟨r,t⟩ := Cyclic.complementary m a (a+i.val)
  rw [add_sub_cancel_left] at r t
  have pk : 0 < Cyclic.κ m a (a+i.val) := by linarith [particle_positive ha hm]
  have ne : a + i.val ≠ 0 := by
    intro bad
    rw [bad] at pk
    simp [Cyclic.κ,particleMass,angle] at pk
  have eq : (swap m a z i).val = a + i.val := by
    rw [swap,ite_eq_left (show pole m a z i from p),dite_eq_left ne]
  refine ⟨eq,?_⟩
  rw [lost,zero,eq,add_sub_cancel_left]
  exact ⟨rate_of_energy pk ((energy_of_rate (i := i) p).trans (congrArg ofReal t)),hp⟩

theorem swap_lost (hm : 0 < m) (ha : a ≠ 0) (_hs : z ∈ sheet h m) (l : lost m a z i) :
    (swap m a z i).val = i.val - a ∧ pole m a z (swap m a z i) := by
  have ne : i.val - a ≠ 0 := by
    intro bad
    have hp := l.2
    rw [bad] at hp
    simp [Cyclic.pole,particleMass,angle] at hp
  have np : ¬ pole m a z i := fun p => disjoint hm ha p l.1
  have eq : (swap m a z i).val = i.val - a := by
    rw [swap,ite_eq_right np,ite_eq_left l,dite_eq_left ne]
  refine ⟨eq,?_⟩
  rw [pole,eq]
  have en : z = Cyclic.energy m a i.val := energy_of_rate (i := i) l.1
  exact rate_of_energy l.2 (en.trans (congrArg ofReal (Cyclic.complementary m a i.val).2.symm))

theorem involution (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m) :
    Function.Involutive (swap m a z) := by
  intro j
  by_cases p : pole m a z j
  · obtain ⟨e,l⟩ := swap_pole hm ha hs p
    apply Subtype.ext
    rw [(swap_lost hm ha hs l).1,e,add_sub_cancel_left]
  by_cases l : lost m a z j
  · obtain ⟨e,q⟩ := swap_lost hm ha hs l
    apply Subtype.ext
    rw [(swap_pole hm ha hs q).1,e,add_sub_cancel]
  rw [swap_fixed p l,swap_fixed p l]

theorem swap_injective (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m) :
    Function.Injective (swap m a z) := (involution hm ha hs).injective

theorem kept_sign (hm : 0 < m) (hs : z ∈ sheet h m)
    (e : zero m a z i) (l : ¬ lost m a z i) (ne : i.val ≠ a) :
    0 < Cyclic.signTest a i.val := by
  have neg : Cyclic.pole m a (i.val-a) < 0 := by
    refine lt_of_le_of_ne (le_of_not_gt (fun p => l ⟨e,p⟩)) ?_
    intro h0
    have en : z = Cyclic.energy m a i.val := energy_of_rate (i := i) e
    rw [← (Cyclic.complementary m a i.val).2,h0,ofReal_sub,ofReal_pow,ofReal_pow,ofReal_zero,
      zero_pow (by decide : 2 ≠ 0),sub_zero] at en
    have t : (particleMass m (i.val - a) : ℂ)^2 - z ∈ slitPlane :=
      Set.mem_iInter.mp hs ⟨i.val-a,sub_ne_zero.mpr ne⟩
    rw [en, sub_self,mem_slitPlane_iff] at t
    simp at t
  rw [(Cyclic.complementary m a i.val).1,Cyclic.gap] at neg
  by_contra! h
  exact neg.not_ge (mul_nonneg_of_nonpos_of_nonpos (by linarith) h)

end Toda.PairNet
