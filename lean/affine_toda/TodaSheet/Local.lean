module

public import TodaSheet.Realize
public import TodaSheet.ModeShift
public import TodaSheet.SchurCompact
public import TodaDet.Operator
public import TodaResolvent.RieszResolvent

/-! A fixed pair of multiplication maps works near every sheet point.
The free inverse is analytic there. Its Birman–Schwinger correction
is compact and the inverse of I+Q is meromorphic. -/
@[expose] public section
noncomputable section
namespace Toda.Sheet
open Filter Topology MeasureTheory Toda.WeakDomain Toda.Modal
open Toda.CyclicLimit (Particle sheet first second kernel determinant good finite)
open Toda.Classical (particleMass)
open Toda.Weight (Aux)
open Toda.Riesz (Resolves konno)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

theorem complete (h : ℕ) [NeZero h] : CompleteSpace (plane h) := by
  have c : Continuous (fun f : State (ZMod h) => ∑ i, f i) :=
    continuous_finsetSum _ fun i _ => continuous_apply i
  have t : IsClosed (plane h : Set (State (ZMod h))) := isClosed_eq c continuous_const
  exact t.isComplete.completeSpace_coe

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem nearby (hz : z ∈ sheet h m) :
    ∃ (L : State (ZMod h) →L[ℂ] Aux m a) (B : Aux m a →L[ℂ] State (ZMod h))
      (R : ℂ → State (ZMod h) →L[ℂ] State (ZMod h)),
      AnalyticAt ℂ R z ∧ (∀ w r, R w r ∈ plane h) ∧
      IsCompactOperator (L.comp ((R z).comp B)) ∧
      ∀ᶠ w in 𝓝[≠] z, Free m a ξ w L B (R w) ∧ IsUnit (Riesz.birman L B (R w)) := by
  have := finite hm ha
  obtain ⟨L,B,p,T⟩ := family hm ha reg
  obtain ⟨S,D,q⟩ := T z hz
  obtain ⟨R,r,a,v,e⟩ := FreeMode.local_free D.image D.inverse
  refine ⟨L,B,R,a,v,?_,?_⟩
  · rw [r,q]
    exact Schur.compact (Det.nuclear hm ha reg hz)
  filter_upwards [Net.discrete hm ha reg hz,mem_nhdsWithin_of_mem_nhds
    ((CyclicLimit.sheet_open h m).mem_nhds hz),e.filter_mono nhdsWithin_le_nhds] with w n hw t
  obtain ⟨U,H,j⟩ := T w hw
  have y : (R w).comp B = U.comp B := by
    apply ContinuousLinearMap.ext
    intro g
    exact (t (U (B g)) _ (p g)).mp ((H.inverse _ _ (p g)).mpr rfl)
  refine ⟨⟨H.factor,v w,t⟩,?_⟩
  change IsUnit (1 + L.comp ((R w).comp B))
  rw [y,j]
  exact Det.invertible hm ha reg hw n

theorem meromorphic (hz : z ∈ sheet h m) :
    ∃ R : ℂ → State (ZMod h) →L[ℂ] State (ZMod h), MeromorphicAt R z ∧
      (∀ w r, R w r ∈ plane h) ∧ ∀ᶠ w in 𝓝[≠] z, ∀ u f : State (ZMod h), f ∈ plane h →
        (Graph (Regular.matrix m a ξ) w u f ↔ R w f = u) := by
  obtain ⟨L,B,R,analytic,v,c,t⟩ := nearby hm ha reg hz
  have k : IsCompactOperator (Riesz.birman L B (R z) - 1 : Aux m a →L[ℂ] Aux m a) := by
    change IsCompactOperator (1 + L.comp ((R z).comp B) - 1 : Aux m a →L[ℂ] Aux m a)
    rwa [add_sub_cancel_left]
  have d := Riesz.compact_inverse (Riesz.analytic_birman L B analytic)
    (t.mono (fun _ g => g.2)).frequently k
  let J (w) := Ring.inverse (Riesz.birman L B (R w))
  refine ⟨fun w => konno L B (R w) (J w),Riesz.konno_meromorphic L B analytic d.2,?_,?_⟩
  · exact fun w x => (plane h).sub_mem (v w x) (v w (B (J w (L (R w x)))))
  filter_upwards [t] with w hw
  intro u f hf
  rw [hw.1.graph _ _ hf]
  exact Riesz.solution L B _ _
    (fun x => DFunLike.congr_fun (Ring.inverse_mul_cancel _ hw.2) x)
    (fun x => DFunLike.congr_fun (Ring.mul_inverse_cancel _ hw.2) x) _ _

end Toda.Sheet
