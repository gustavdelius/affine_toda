module

public import TodaHeat.Correction
public import TodaHeat.JacobiLimit
public import TodaHeat.LaplaceTrace

/-! The trace identity on the physical zero-sum subspace.
At every negative energy both inverses exist. Their difference
is the sum of two integrals of rank-one operators. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Complex
open Toda.Classical (particleMass conjugate_mass)
open Toda.Cyclic (κ pole)
open Toda.CyclicLimit (Particle sheet determinant)
variable {h : ℕ} [NeZero h] {m s : ℝ} {a : ZMod h} {ξ : ℂ}
open Toda.Modal (plane modes nonsingular)
open Toda.FreeMode (H project assemble)
open Toda.CyclicLimit (first second kernel good finite)
open Toda.WeakDomain (State Graph)
open Toda.Weight (Aux)
open Toda.Gauss (column_action)

abbrev Op (h : ℕ) [NeZero h] := plane h →L[ℂ] plane h
abbrev Potential (h : ℕ) := ℝ → ZMod h → ZMod h → ℂ
def vacuum (h : ℕ) [NeZero h] (m : ℝ) : Potential h := fun _ i j => Physical.free h m i j

def Resolves (V : Potential h) (z : ℂ) (R : Op h) : Prop :=
  ∀ u f : plane h, Graph V z u.val f.val ↔ R f = u

theorem Resolves.unique {V : Potential h} {z : ℂ} {R S : Op h}
    (r : Resolves V z R) (u : Resolves V z S) : R = S :=
  ContinuousLinearMap.ext fun f => (r _ f).mp ((u _ f).mpr rfl)

def minor (m : ℝ) (a : ZMod h) (ξ : ℂ) (s : ℝ) :=
  Minor.resolvent (CyclicLimit.measure m a) (kernel m a ξ (-(s:ℂ)))

def Expansion (m : ℝ) (a : ZMod h) (ξ : ℂ) (s : ℝ) (A : Op h) : Prop :=
  let μ := CyclicLimit.measure m a
  let v := incoming h m s
  let u := outgoing m a ξ s
  ∀ f, A f = (∫ x, v x f • u x ∂μ) -
    ∫ x, ∫ y, (minor m a ξ s x y * v y f) • u x ∂μ ∂μ

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem resolvents (hs : 0 < s) :
    ∃ R S : Op h, Resolves (Regular.matrix m a ξ) (-(s:ℂ)) R ∧
      Resolves (vacuum h m) (-(s:ℂ)) S ∧
      Minor.Good (minor m a ξ s) ∧ Expansion m a ξ s (S-R) := by
  have := finite hm ha
  let _ : MetricSpace (Fin h) := TopologicalSpace.metrizableSpaceMetric (Fin h)
  obtain ⟨_,_,_,hl,hx⟩ := Physical.quantize_all (α := ℝ × Fin h)
  have t := negative h m hs
  have n := nonzero hm ha reg hs
  obtain ⟨k,p,q⟩ := Minor.inverse hl (Eventually.of_forall hx) (good hm ha reg t) n
  obtain ⟨L,B,l,b⟩ := Weight.maps hm ha reg
  choose W r d using fun c : Particle h => Kernel11.solve (PairNet.positive t c)
  have D : Sheet.Free m a ξ (-(s:ℂ)) L B (assemble W) := by
    refine ⟨Weight.factors l b,FreeMode.physical W,?_⟩
    intro u f hf
    have g := FreeMode.solve d hf
    exact ⟨fun a => sub_eq_zero.mp (FreeMode.free_unique (FreeMode.diff g a)),fun e => e ▸ g⟩
  let T := 1 - Minor.operator (CyclicLimit.measure m a) k
  have e : Riesz.birman L B (assemble W) =
      1 + Minor.operator (CyclicLimit.measure m a) (good hm ha reg t) :=
    congrArg (1 + ·) (Sheet.composition b l hm ha reg t W r)
  have l' : Function.LeftInverse T (Riesz.birman L B (assemble W)) := by
    rw [e]
    exact fun x => DFunLike.congr_fun q x
  have r' : Function.RightInverse T (Riesz.birman L B (assemble W)) := by
    rw [e]
    exact fun x => DFunLike.congr_fun p x
  obtain ⟨R,g,v⟩ := D.konno l' r'
  let S := ((assemble W).codRestrict (plane h) (FreeMode.physical W)).comp (plane h).subtypeL
  refine ⟨R,S,v,?_,k,?_⟩
  · intro u f
    exact (D.inverse u.val f.val f.property).trans
      (show (S f).val = u.val ↔ S f = u from Subtype.val_injective.eq_iff)
  intro f
  refine Eq.trans ?_ (correction b l r hs hm ha reg k f)
  apply Subtype.ext
  change assemble W f.val - (R f).val = assemble W (B (T (L (assemble W f.val))))
  rw [g,Riesz.konno,sub_apply,ContinuousLinearMap.comp_apply,ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.comp_apply,ContinuousLinearMap.comp_apply,sub_sub_cancel]

theorem diagonal (hs : 0 < s) :
    let μ := CyclicLimit.measure m a
    let v := incoming h m s
    let u := outgoing m a ξ s
    (∫ x, v x (u x) ∂μ) - (∫ x, ∫ y, minor m a ξ s x y * v y (u x) ∂μ ∂μ) =
      logDeriv (determinant m a ξ) (-(s:ℂ)) := by
  have := finite hm ha
  let _ : MetricSpace (Fin h) := TopologicalSpace.metrizableSpaceMetric (Fin h)
  obtain ⟨_,_,_,hl,hx⟩ := Physical.quantize_all (α := ℝ × Fin h)
  have t := negative h m hs
  have n := nonzero hm ha reg hs
  exact tendsto_nhds_unique
    (jacobi hl hx (good hm ha reg t) (paired (waves hm ha reg hs)) n
      (derivative_kernel m a ξ hs))
    (CyclicLimit.trace_limit hm ha reg hl (Eventually.of_forall hx) t n)

theorem relative (P : PartialTrace (plane h)) (hs : 0 < s)
    {R S : Op h} (r : Resolves (Regular.matrix m a ξ) (-(s:ℂ)) R)
    (u : Resolves (vacuum h m) (-(s:ℂ)) S) :
    Tendsto (fun n => P.tr n (R-S)) atTop (𝓝 (-logDeriv (determinant m a ξ) (-(s:ℂ)))) := by
  have := Sheet.complete h
  have := finite hm ha
  obtain ⟨A,B,p,q,k,g⟩ := resolvents hm ha reg hs
  rw [r.unique p,u.unique q,← neg_sub B A]
  have w := waves hm ha reg hs
  rw [← diagonal hm ha reg hs]
  refine (trace_limit P k w.cu w.cv w.bu w.bv g).neg.congr' ?_
  exact Eventually.of_forall fun n => (map_neg (P.tr n) (B-A)).symm

end Toda.Heat
