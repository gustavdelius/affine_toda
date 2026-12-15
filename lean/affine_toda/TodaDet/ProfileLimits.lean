module

public import TodaDet.ProfileTails
public import TodaFluctuation.CyclicIndependent

/-! Distinct exponential rates do not alter the Fourier normalizations when their spread is smaller than the decay rate. -/
@[expose] public section
noncomputable section
namespace Toda.ProfileDet
open Filter Topology Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Modal (mix modes change nonsingular)
open Toda.CyclicLimit (Particle first second)
open Toda.Classical (wave particleMass particle_positive)
open Toda.Cyclic (single channel)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

open ZMod AddChar

theorem normalize (b c : Particle h) :
    ∑ j, (modes h)⁻¹ b.val j * channel c.val j =
      if b = c then channel c.val 0 else 0 := by
  have e (j : ZMod h) : channel c.val j = wave c.val j * channel c.val 0 := by
    simp only [channel,wave,sub_eq_add_neg,mul_add,mul_neg,mul_one,mul_zero,
      map_add_eq_mul,map_neg_eq_inv,map_zero_eq_one]
    ring
  have t : (∑ j, (modes h)⁻¹ b.val j * wave c.val j) =
      (1 : Matrix (ZMod h) (ZMod h) ℂ) b.val c.val :=
    congrArg (fun M : Matrix (ZMod h) (ZMod h) ℂ => M b.val c.val)
      (Matrix.nonsing_inv_mul _ (nonsingular h))
  have w : ∑ j, (modes h)⁻¹ b.val j * channel c.val j =
      (∑ j, (modes h)⁻¹ b.val j * wave c.val j) * channel c.val 0 := by
    rw [Finset.sum_mul]
    exact Finset.sum_congr rfl fun j _ => by rw [e j,mul_assoc]
  rw [w,t,Matrix.one_apply]
  by_cases n : b = c
  · simp [n]
  have ne : b.val ≠ c.val := fun h => n (Subtype.ext h)
  simp [n,ne]

theorem projected (kr : ∀ i : Particle h, rate m i.val z = ↑(k i))
    (b c : Particle h) (d : ℂ) (x : ℝ) :
    exp (-(k b:ℂ)*x) * u m a ξ z b c x - (if b=c then d else 0) =
      (∑ j, (modes h)⁻¹ b.val j * (exp (((k c-k b:ℝ):ℂ)*x) *
        (U m a c.val ξ j x + X m a c.val z * W m a c.val ξ j x - d * channel c.val j))) /
        channel c.val 0 := by
  let E := exp (((k c-k b:ℝ):ℂ)*x)
  let R (j : ZMod h) := U m a c.val ξ j x + X m a c.val z * W m a c.val ξ j x
  have t (j : ZMod h) : (modes h)⁻¹ b.val j * (E * (R j - d * channel c.val j)) =
      exp (-(k b:ℂ)*x) * ((modes h)⁻¹ b.val j * incoming m a c.val ξ z j x) -
      (E*d) * ((modes h)⁻¹ b.val j * channel c.val j) := by
    have e : exp (-(k b:ℂ)*x) * exp (rate m c.val z*x) = E := by
      rw [← exp_add,kr]
      unfold E
      rw [ofReal_sub]
      congr 1
      ring
    unfold R
    rw [incoming,profile,one_mul,← e]
    ring
  change _ = (∑ j, (modes h)⁻¹ b.val j * (E * (R j - d * channel c.val j))) / _
  simp only [t,Finset.sum_sub_distrib,← Finset.mul_sum,normalize,u,mix,sub_div,mul_div_assoc]
  by_cases ne : b = c
  · have e : E = 1 := by simp [E,ne]
    simp [ne,e,Cyclic.channel_ne _ 0 c.property]
  simp [ne]

theorem limits (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (kr : ∀ i : Particle h, rate m i.val z = ↑(k i))
    (gap : ∀ i j, |k i - k j| < particleMass m a) (b c : Particle h) :
    Tendsto (fun x : ℝ => exp (-(k b:ℂ)*x) * u m a ξ z b c x)
      atBot (𝓝 (if b = c then 1 else 0)) ∧
    Tendsto (fun x : ℝ => exp (-(k b:ℂ)*x) * u m a ξ z b c x)
      atTop (𝓝 (if b = c then X m a c.val z else 0)) := by
  have q (j : ZMod h) := tails hm ha reg (gap c b) c.val j (X m a c.val z)
  constructor
  · apply tendsto_iff_norm_sub_tendsto_zero.mpr
    have t := (tendsto_finsetSum Finset.univ fun j _ =>
      (q j).1.const_mul ((modes h)⁻¹ b.val j)).div_const (channel c.val 0)
    simp only [mul_zero,Finset.sum_const_zero,zero_div] at t
    simp_rw [projected kr]
    simpa only [norm_zero] using t.norm
  · apply tendsto_iff_norm_sub_tendsto_zero.mpr
    have t := (tendsto_finsetSum Finset.univ fun j _ =>
      (q j).2.const_mul ((modes h)⁻¹ b.val j)).div_const (channel c.val 0)
    simp only [mul_zero,Finset.sum_const_zero,zero_div] at t
    simp_rw [projected kr]
    simpa only [norm_zero] using t.norm

end Toda.ProfileDet
