module

public import TodaFluctuation.Incident
public import TodaFluctuation.FoldFactor
public import TodaFluctuation.Cyclic

/-! Static pair a, −a and a probe in the self-conjugate channel. -/
@[expose] public section
noncomputable section
namespace Toda.Pair
open Toda.Classical Toda.Hirota Toda.Probe Complex ZMod AddChar
open scoped Real
variable {h : ℕ} [NeZero h]
def pair (a : ZMod h) : Bool → ZMod h
  | false => a
  | true => -a

theorem regular (a : ZMod h) (ha : a ≠ 0) : Toda.Waves.Regular (pair a) 0 := by
  intro i l lt
  obtain ⟨rfl,rfl⟩ : i = false ∧ l = true := by revert lt; cases i <;> cases l <;> decide
  simp only [pair, Pi.zero_apply, sub_zero, cosh_zero, Toda.Cyclic.opposite a ha,
    ← ofReal_add, add_sub_cancel, cos_pi]
  norm_num

theorem pair_coeff (a : ZMod h) (ha : a ≠ 0) :
    interaction a (-a) 0 = (Real.cos (angle a):ℂ)^2 := by
  rw [interaction, Toda.Cyclic.opposite a ha, ← ofReal_sub, ← ofReal_add,
    add_sub_cancel, show angle a - (π-angle a) = -(π-2*angle a) by ring, ← ofReal_cos,
    Real.cos_neg, Real.cos_pi_sub, Real.cos_two_mul, cos_pi, cosh_zero]
  push_cast
  ring

theorem expansion (m : ℝ) (a : ZMod h) (ξ : ℂ) (w : ℂ) (j : ZMod h) (x : ℝ)
    (ha : a ≠ 0) :
    (∑ s, static m (pair a) (fun _ => ξ) (fun _ => w) j x s) =
    let E := exp ((particleMass m a:ℂ)*x)
    1 + ((wave a j + wave (-a) j)*exp ξ)*E*w +
      ((Real.cos (angle a):ℂ)^2*exp ξ^2)*E^2*w^2 := by
  have u : (Finset.univ : Finset (Finset Bool)) = {∅,{false},{true},{false,true}} := by decide
  have mm : particleMass m (-a) = particleMass m a := by
    rw [particleMass, particleMass, Toda.Cyclic.opposite a ha, Real.sin_pi_sub]
  have ww : wave (-a) j = (wave a j)⁻¹ := by simp [wave, neg_mul, map_neg_eq_inv]
  have ne : wave a j ≠ 0 := phase_ne _
  rw [u, Finset.sum_insert (by decide), Finset.sum_insert (by decide),
    Finset.sum_insert (by decide), Finset.sum_singleton]
  simp [static, interactions, Finset.prod_filter, pair, pulse, pair_coeff a ha, mm, ww, exp_add, show ¬ true < false by decide]
  field_simp
  ring

end Toda.Pair
