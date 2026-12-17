module

public import TodaSheet.Rows
public import TodaSheet.ModeSolve
public import TodaContinuum.Operator

/-! Identify the composed operator with the actual whole-line
Birman–Schwinger kernel from the determinant theorem. -/
@[expose] public section
noncomputable section
namespace Toda.Sheet
open Filter Topology MeasureTheory Toda.WeakDomain Toda.Modal
open Toda.CyclicLimit (Particle sheet first second kernel determinant good finite)
open Toda.Classical (particleMass)
open Toda.Weight (Aux)
open Toda.FreeMode (project assemble)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

variable {L : State (ZMod h) →L[ℂ] Aux m a} {B : Aux m a →L[ℂ] State (ZMod h)}
    (b : ∀ g i, ∀ᵐ x : ℝ, B g i x = ∑ j : Fin h,
      Physical.delta m a ξ i (ZMod.finEquiv h j) x * g (x,j))

variable (l : ∀ f (i : Fin h), ∀ᵐ x : ℝ, L f (x,i) = f (ZMod.finEquiv h i) x)
    (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (hz : z ∈ sheet h m)
include b hm ha reg hz

theorem action (g : Aux m a) (x : ℝ) (i : Fin h) :
    Minor.action (CyclicLimit.measure m a) (kernel m a ξ z) g (x,i) =
      ∑ c : Particle h, modes h (ZMod.finEquiv h i) c.val *
        ∫ y, Pais.green (Regular.rate m c.val z) x y * project c (B g) y := by
  have ok := integrable hm ha reg hz g
  have e (t) : kernel m a ξ z (x,i) t * g t =
      ∑ c : Particle h, modes h (ZMod.finEquiv h i) c.val * row m a ξ z g c x t := by
    simp only [kernel,Minor.entries,Finset.sum_mul,row,second,Matrix.of_apply,CyclicLimit.rates,
      mul_assoc]
  unfold Minor.action
  simp_rw [e]
  rw [integral_finsetSum _ (fun c _ => (ok c x).const_mul (modes h (ZMod.finEquiv h i) c.val))]
  exact Finset.sum_congr rfl fun c _ => by rw [integral_const_mul,integrate b g c x (ok c x)]

include l in
theorem composition (R : Particle h → FreeMode.H →L[ℂ] FreeMode.H)
    (r : ∀ c (f : FreeMode.H), R c f =ᵐ[volume] fun x =>
      ∫ y, Pais.green (Regular.rate m c.val z) x y * f y) :
    letI := finite hm ha
    L.comp ((assemble R).comp B) =
      Minor.operator (CyclicLimit.measure m a) (good hm ha reg hz) := by
  have := finite hm ha
  apply ContinuousLinearMap.ext
  intro g
  apply Lp.ext
  refine EventuallyEq.trans ?_ (Minor.representation (good hm ha reg hz) g).symm
  apply (Weight.ae_iff m a _).mpr
  intro i
  have t := FreeMode.combine_ae (fun c : Particle h => modes h (ZMod.finEquiv h i) c.val)
    (fun c => R c (project c (B g)))
  filter_upwards [l (assemble R (B g)) i,t,ae_all_iff.mpr (fun c => r c (project c (B g)))]
    with x q d u
  change L (assemble R (B g)) (x,i) = Minor.action _ _ _ (x,i)
  rw [q,action b hm ha reg hz]
  exact d.trans (Finset.sum_congr rfl (fun c _ => congrArg (_ * ·) (u c)))

end Toda.Sheet
