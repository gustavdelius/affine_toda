module

public import TodaDet.Identity
public import TodaSheet.Spectrum
public import Mathlib.Analysis.Calculus.LogDeriv

/-! Pair the denominator of each channel with the numerator of its
charge conjugate. The normalized roots are real and have modulus ≤ 1. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Complex
open Toda.Classical (particleMass conjugate_mass)
open Toda.Cyclic (κ pole)
open Toda.CyclicLimit (Particle sheet determinant)
variable {h : ℕ} [NeZero h] {m s : ℝ} {a : ZMod h} {ξ : ℂ}

def bar (h : ℕ) : Equiv.Perm (Particle h) where
  toFun i := ⟨-i.val,neg_ne_zero.mpr i.property⟩
  invFun i := ⟨-i.val,neg_ne_zero.mpr i.property⟩
  left_inv i := Subtype.ext (neg_neg i.val)
  right_inv i := Subtype.ext (neg_neg i.val)

def well (m : ℝ) (a b : ZMod h) (z : ℂ) :=
  (Regular.rate m b z - κ m a b) / (Regular.rate m b z + κ m a b)

omit [NeZero h] in
theorem bound (m : ℝ) (a b : ZMod h) : κ m a b ^ 2 ≤ particleMass m b ^ 2 := by
  have t := Cyclic.energy_sine m a b
  unfold Cyclic.energy at t
  exact sub_nonneg.mp (t.symm ▸ (by positivity : 0 ≤ particleMass m b ^ 2 *
    Real.sin (Classical.angle a - Classical.angle b)^2))

theorem product (m : ℝ) (a : ZMod h) (z : ℂ) :
    (∏ i : Particle h, Regular.X m a i.val z) =
    ∏ i : Particle h, well m a i.val z := by
  have e (i : Particle h) :
      Regular.rate m ((bar h) i).val z + κ m a ((bar h) i).val =
        Regular.rate m i.val z - pole m a i.val := by
    change Regular.rate m (-i.val) z + κ m a (-i.val) = _
    rw [Cyclic.conjugate_zero m a i.val i.property,Regular.rate,conjugate_mass,ofReal_neg,sub_eq_add_neg]
    rfl
  unfold Regular.X well
  rw [Finset.prod_div_distrib,Finset.prod_div_distrib,← Equiv.prod_comp (bar h)
    (fun i : Particle h => Regular.rate m i.val z + κ m a i.val)]
  simp_rw [e]

theorem negative (h : ℕ) [NeZero h] (m : ℝ) (hs : 0 < s) : -(s:ℂ) ∈ sheet h m := by
  refine Set.mem_iInter.mpr fun i => ?_
  change (particleMass m i.val:ℂ)^2 - -(s:ℂ) ∈ slitPlane
  rw [sub_neg_eq_add,← ofReal_pow,← ofReal_add,ofReal_mem_slitPlane]
  positivity

def root (M s : ℝ) := Real.sqrt (M^2+s)

theorem root_pos (M : ℝ) (hs : 0 < s) : 0 < root M s :=
  Real.sqrt_pos.mpr (by positivity)

theorem root_sq (M : ℝ) (hs : 0 < s) : root M s ^ 2 = M^2+s :=
  Real.sq_sqrt (by positivity)

omit [NeZero h] in
theorem at_negative (m : ℝ) (b : ZMod h) (hs : 0 < s) :
    Regular.rate m b (-(s:ℂ)) = root (particleMass m b) s ∧
    HasDerivAt (Regular.rate m b) (-(2*(root (particleMass m b) s : ℂ))⁻¹) (-(s:ℂ)) := by
  have e : -(s:ℂ) = (particleMass m b:ℂ)^2 - (root (particleMass m b) s:ℂ)^2 := by
    rw [← ofReal_pow (root _ _),root_sq _ hs,ofReal_add,ofReal_pow]
    ring
  rw [e,Regular.rate]
  exact ⟨Folded.kappa_at (root_pos _ hs) _,Folded.kappa_deriv (root_pos _ hs) _⟩

omit [NeZero h] in
theorem safe (m : ℝ) (a b : ZMod h) (hs : 0 < s) :
    Regular.rate m b (-(s:ℂ)) - κ m a b ≠ 0 ∧
    Regular.rate m b (-(s:ℂ)) + κ m a b ≠ 0 := by
  rw [(at_negative m b hs).1,← ofReal_sub,← ofReal_add]
  have q : κ m a b ^ 2 < root (particleMass m b) s ^ 2 := by
    rw [root_sq _ hs]
    exact (bound m a b).trans_lt (lt_add_of_pos_right _ hs)
  refine ⟨ofReal_ne_zero.mpr fun e => ?_,ofReal_ne_zero.mpr fun e => ?_⟩
  · rw [sub_eq_zero.mp e] at q
    exact lt_irrefl _ q
  · rw [eq_neg_of_add_eq_zero_left e,neg_sq] at q
    exact lt_irrefl _ q

end Toda.Heat
