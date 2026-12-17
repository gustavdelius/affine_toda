module

public import TodaHeat.Levels

/-! The negative logarithmic derivative of the physical-sheet
determinant, evaluated on the negative real axis. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Complex
open Toda.Classical (particleMass conjugate_mass)
open Toda.Cyclic (κ pole)
open Toda.CyclicLimit (Particle sheet determinant)
variable {h : ℕ} [NeZero h] {m s : ℝ} {a : ZMod h} {ξ : ℂ}

omit [NeZero h] in
theorem well_derivative (m : ℝ) (a b : ZMod h) (hs : 0 < s) :
    well m a b (-(s:ℂ)) ≠ 0 ∧ DifferentiableAt ℂ (well m a b) (-(s:ℂ)) ∧
    -logDeriv (well m a b) (-(s:ℂ)) =
      ↑(κ m a b / (root (particleMass m b) s * (particleMass m b ^ 2 + s - κ m a b ^ 2))) := by
  obtain ⟨p,q⟩ := safe m a b hs
  obtain ⟨e,d⟩ := at_negative m b hs
  have r := d.sub_const (κ m a b:ℂ)
  have t := d.add_const (κ m a b:ℂ)
  refine ⟨div_ne_zero p q,(r.div t q).differentiableAt,?_⟩
  unfold well
  rw [logDeriv_fun_div (f := fun z => Regular.rate m b z - κ m a b)
    (g := fun z => Regular.rate m b z + κ m a b) (-(s:ℂ)) p q r.differentiableAt t.differentiableAt,
    logDeriv_apply,logDeriv_apply,r.deriv,t.deriv,e]
  rw [e] at p q
  have n := ofReal_ne_zero.mpr (root_pos (particleMass m b) hs).ne'
  rw [← root_sq _ hs,ofReal_div,ofReal_mul,ofReal_sub,ofReal_pow,ofReal_pow,
    sq_sub_sq]
  field_simp
  ring

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem factor (hs : 0 < s) :
    determinant m a ξ =ᶠ[𝓝 (-(s:ℂ))] fun z =>
      ∏ i : Particle h, well m a i.val z := by
  have t : -(s:ℂ) ∈ sheet h m := negative h m hs
  have e (i : Particle h) : ∀ᶠ w in 𝓝 (-(s:ℂ)), Regular.rate m i.val w ≠ pole m a i.val := by
    apply (PairNet.analytic t i).continuousAt.eventually_ne
    have n := (safe m a (-i.val) hs).2
    rw [Cyclic.conjugate_zero m a i.val i.property,Regular.rate,conjugate_mass,
      ofReal_neg,← sub_eq_add_neg] at n
    exact sub_ne_zero.mp n
  filter_upwards [(CyclicLimit.sheet_open h m).mem_nhds t,eventually_all.mpr e] with w hw g
  exact (Det.identity hm ha reg hw g).trans (product m a w)

theorem transform (hs : 0 < s) :
    -logDeriv (determinant m a ξ) (-(s:ℂ)) =
      ∑ i : Particle h, (↑(κ m a i.val / (root (particleMass m i.val) s *
        (particleMass m i.val ^ 2 + s - κ m a i.val ^ 2))) : ℂ) := by
  have t (i : Particle h) := well_derivative m a i.val hs
  rw [(logDeriv_congr_nhds (factor hm ha reg hs)).eq_of_nhds,
    logDeriv_fun_prod (f := fun i : Particle h => well m a i.val)
      (fun i _ => (t i).1) (fun i _ => (t i).2.1),← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun i _ => (t i).2.2

theorem nonzero (hs : 0 < s) : determinant m a ξ (-(s:ℂ)) ≠ 0 := by
  rw [(factor hm ha reg hs).eq_of_nhds]
  exact Finset.prod_ne_zero_iff.mpr fun i _ => (well_derivative m a i.val hs).1

end Toda.Heat
