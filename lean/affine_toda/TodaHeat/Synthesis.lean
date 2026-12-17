module

public import TodaHeat.Waves
public import TodaHeat.GaussBochner

/-! Both free factors in the physical resolvent formula are represented
by the same Green columns used in the kernel derivative. -/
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

variable {L : State (ZMod h) →L[ℂ] Aux m a} {B : Aux m a →L[ℂ] State (ZMod h)}
    (b : ∀ g i, ∀ᵐ x : ℝ, B g i x = ∑ j : Fin h,
      Physical.delta m a ξ i (ZMod.finEquiv h j) x * g (x,j))
    (l : ∀ f (i : Fin h), ∀ᵐ x : ℝ, L f (x,i) = f (ZMod.finEquiv h i) x)
    {R : Particle h → H →L[ℂ] H}
    (r : ∀ c (f : H), R c f =ᵐ[volume] fun x =>
      ∫ y, Pais.green (Regular.rate m c.val (-(s:ℂ))) x y * f y)
    (hs : 0 < s)

include l r hs in
theorem analysis_map (f : plane h) :
    ⇑(L (assemble R f.val)) =ᵐ[CyclicLimit.measure m a] fun x => incoming h m s x f := by
  apply (Weight.ae_iff m a _).mpr
  intro i
  have t := FreeMode.combine_ae (fun c : Particle h => modes h (ZMod.finEquiv h i) c.val)
    (fun c => R c (project c f.val))
  filter_upwards [l (assemble R f.val) i,t,ae_all_iff.mpr (fun c => r c (project c f.val))]
    with x u v w
  rw [u,FreeMode.formula,v,incoming_apply]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [w c,(at_negative m c.val hs).1,wave,column_action (root_pos _ hs)]
  rfl

def source (ξ : ℂ) (g : Aux m a) (c : Particle h) (y : ℝ × Fin h) :=
  first m a ξ y.1 c y.2 * g y

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem source_int (g : Aux m a) (c : Particle h) :
    Integrable (source ξ g c) (CyclicLimit.measure m a) := by
  have := finite hm ha
  obtain ⟨_,_,q⟩ := (Det.U₁ hm ha reg c).bound
  exact ((Lp.memLp g).integrable (by norm_num)).bdd_mul (Det.U₁ hm ha reg c).cont.aestronglyMeasurable
    (Eventually.of_forall q)

include b r hs in
theorem component_map (g : Aux m a) (c : Particle h) :
    R c (project c (B g)) =
      ∫ y, source ξ g c y • wave m s c y.1 ∂CyclicLimit.measure m a := by
  have := finite hm ha
  have e := Gauss.synthesize (root_pos (particleMass m c.val) hs)
    measurable_fst (source_int hm ha reg g c)
  apply Lp.ext
  refine (r c (project c (B g))).trans (EventuallyEq.trans ?_ e.symm)
  refine Eventually.of_forall fun x => ?_
  dsimp only
  rw [← Sheet.integrate b g c x (Sheet.integrable hm ha reg (negative h m hs) g c x)]
  simp only [Sheet.row,(at_negative m c.val hs).1,source,mul_assoc]

include b r hs in
theorem synthesis_map (g : Aux m a) :
    (⟨assemble R (B g),FreeMode.physical R _⟩ : plane h) =
      ∫ y, g y • outgoing m a ξ s y ∂CyclicLimit.measure m a := by
  have := Sheet.complete h
  let q (c : Particle h) (y : ℝ × Fin h) := source ξ g c y • wave m s c y.1
  have i (c) : Integrable (q c) (CyclicLimit.measure m a) :=
    Gauss.synth_integrable (root_pos _ hs) measurable_fst (source_int hm ha reg g c)
  have e (y) : g y • outgoing m a ξ s y = ∑ c : Particle h, emit c (q c y) := by
    rw [outgoing,Finset.smul_sum]
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [← map_smul,smul_smul,mul_comm]
    rfl
  simp_rw [e]
  rw [integral_finsetSum _ (fun c _ => (emit c).integrable_comp (i c))]
  simp_rw [ContinuousLinearMap.integral_comp_comm _ (i _)]
  apply Subtype.ext
  change _ = (plane h).subtypeL _
  rw [map_sum]
  funext j
  change assemble R (B g) j = _
  rw [FreeMode.formula,Finset.sum_apply]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [component_map b r hs hm ha reg]
  rfl

end Toda.Heat
