module

public import TodaDet.Kernel
public import TodaDet.ProfileLimits
public import TodaDet.ProfileOde

/-! The scaled incoming columns are bounded on both ends because
their two normalized limits exist. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory Complex
open Toda.CyclicLimit (Particle sheet first second)
open Toda.Classical (particleMass particle_positive)
open Toda.ProfileDet (u y f)
variable {h : ℕ} [NeZero h] {m d R : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

structure Inputs (m : ℝ) (a : ZMod h) (ξ z : ℂ) (R : ℝ) (k : Particle h → ℝ) : Prop where
  hm : 0 < m
  ha : a ≠ 0
  reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0
  rates : ∀ i, Regular.rate m i.val z = ↑(k i)
  away : ∀ i : Particle h, Regular.rate m i.val z ≠ Cyclic.pole m a i.val
  pos : ∀ i, 0 < k i
  close : ∀ i, |k i-R| ≤ particleMass m a/4

variable (H : Inputs m a ξ z R k)
include H

theorem Inputs.mass : 0 < particleMass m a := particle_positive H.ha H.hm

theorem Inputs.gap (b c) : |k b - k c| < particleMass m a := by
  obtain ⟨p,q⟩ := abs_le.mp (H.close b)
  obtain ⟨r,s⟩ := abs_le.mp (H.close c)
  exact abs_lt.mpr ⟨by linarith [H.mass],by linarith [H.mass]⟩

theorem Inputs.cont (b c) : Continuous (u m a ξ z b c) := by
  obtain ⟨_,hu,_⟩ := ProfileDet.ode H.hm H.ha H.reg H.rates H.away b c
  exact continuous_iff_continuousAt.mpr fun x => (hu x).continuousAt

theorem Inputs.scaled (b c) : BC (fun x => g (particleMass m a) R x * u m a ξ z b c x) := by
  let v (x : ℝ) := exp (-(k b:ℂ)*x) * u m a ξ z b c x
  obtain ⟨l,r⟩ := ProfileDet.limits H.hm H.ha H.reg H.rates H.gap b c
  have t : Continuous v := Continuous.mul (by fun_prop) (H.cont b c)
  obtain ⟨B,p⟩ := Domain.bounded t l r
  have d : BC v := ⟨t,B,(norm_nonneg _).trans (p 0),p⟩
  have e : (fun x => g (particleMass m a) R x * u m a ξ z b c x) =
      fun x => front (particleMass m a) R (k b) x * v x := by
    funext x
    simp only [front,v,neg_mul,exp_neg]
    field_simp
  rw [e]
  exact (front_bound (H.close b)).mul d

theorem Inputs.column (c) : BC (fun s => Y m a ξ z R s c) := by
  have e : (fun s => Y m a ξ z R s c) = fun s : Site h =>
      ∑ b, second h s.1 s.2 b * (g (particleMass m a) R s.1 * u m a ξ z b c s.1) := by
    funext s
    simp only [Y,y,Finset.mul_sum,mul_left_comm]
  rw [e]
  apply BC.sum
  intro b
  exact (U₂ b).mul ((H.scaled b c).comp continuous_fst)

end Toda.Det
