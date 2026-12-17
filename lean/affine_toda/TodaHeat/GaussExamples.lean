module

public import TodaHeat.GaussBase
public import TodaHeat.Levels
public import TodaClassical.Degeneracy

/-! Evaluate the signed sums for the sine-Gordon kink and the cyclic
rank-three example with a threshold zero. -/
@[expose] public section
noncomputable section
namespace Toda.Gauss
open Real
open Toda.Classical (particleMass angle masses_h2 masses_h4)
open Toda.Cyclic (κ)
open Toda.CyclicLimit (Particle)

theorem kink (m t : ℝ) :
    (∑ i : Particle 2, term (particleMass m i.val) (κ m 1 i.val) t) =
      erf (2*m*√t) := by
  have u : (Finset.univ : Finset (Particle 2)) = {⟨1,by decide⟩} := by decide
  rw [u,Finset.sum_singleton]
  change term (particleMass m (1 : ZMod 2)) (κ m 1 (1 : ZMod 2)) t = _
  simp [κ,term,masses_h2]

theorem kink_unit (t : ℝ) :
    (∑ i : Particle 2, term (particleMass (1/2) i.val) (κ (1/2) 1 i.val) t) =
      erf (√t) := by
  rw [kink]
  norm_num

theorem a3 (t : ℝ) :
    (∑ i : Particle 4, term (particleMass 1 i.val) (κ 1 1 i.val) t) =
      (1 + exp (-2*t)) * erf (√(2*t)) := by
  have u : (Finset.univ : Finset (Particle 4)) =
      {⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩} := by decide
  have k₂ : κ 1 1 (2 : ZMod 4) = √2 := by
    have e : angle (1 : ZMod 4) - angle (2 : ZMod 4) = -(π/4) := by
      rw [angle,angle,show (1 : ZMod 4).val = 1 by decide,show (2 : ZMod 4).val = 2 by decide]
      push_cast
      ring
    rw [κ,e,cos_neg,cos_pi_div_four,(masses_h4 1).2.1]
    ring
  have k₃ : κ 1 1 (3 : ZMod 4) = 0 := by
    have e : angle (1 : ZMod 4) - angle (3 : ZMod 4) = -(π/2) := by
      rw [angle,angle,show (1 : ZMod 4).val = 1 by decide,show (3 : ZMod 4).val = 3 by decide]
      push_cast
      ring
    rw [κ,e,cos_neg,cos_pi_div_two,mul_zero]
  rw [u,Finset.sum_insert (by decide),Finset.sum_insert (by decide),Finset.sum_singleton]
  change term (particleMass 1 (1 : ZMod 4)) (κ 1 1 (1 : ZMod 4)) t +
    (term (particleMass 1 (2 : ZMod 4)) (κ 1 1 (2 : ZMod 4)) t +
    term (particleMass 1 (3 : ZMod 4)) (κ 1 1 (3 : ZMod 4)) t) = _
  rw [k₂,k₃,term_zero,add_zero,κ,sub_self,cos_zero,mul_one,
    (masses_h4 1).1,(masses_h4 1).2.1,mul_one,mul_one,term,term,sub_self,mul_zero,
    exp_zero,sq_sqrt (by norm_num : (0 : ℝ) ≤ 2),sqrt_mul (by norm_num : (0 : ℝ) ≤ 2),
    show -t*(2^2-2) = -2*t by ring,add_mul]

end Toda.Gauss
