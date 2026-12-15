module

public import TodaHeat.Exponential
public import TodaHeat.Resolvent
public import TodaHeat.LaplaceGenerator
public import TodaHeat.PhaseGrowth

/-! A heat semigroup has generator minus the weak Schrödinger graph.
All Laplace and resolvent assertions below are consequences. -/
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
open Set
open scoped FourierTransform
open Toda.Laplace (ν)
variable {U V : ℝ → Op h} {W : Potential h}

structure Evolution (W : Potential h) (U : ℝ → Op h) : Prop where
  zero : U 0 = 1
  law : ∀ t u : ℝ, 0 < t → 0 < u → U (t+u) = U t * U u
  strong : ∀ f, ContinuousOn (fun t => U t f) (Ici 0)
  cont : ContinuousOn U (Ioi 0)
  graph : ∀ v f : plane h, Graph W 0 v.val f.val ↔
    HasDerivWithinAt (fun t => U t v) (-f) (Ici 0) 0

theorem Evolution.data (a : Evolution W U) :
    ∀ᶠ c : ℝ in atTop, Integrable (damped U c) ν ∧ Integrable (dampedSquare U c) ∧
      ∀ y : ℝ, Resolves W (-line c y) (verticalInverse U c y) := by
  have := Sheet.complete h
  obtain ⟨C,w,_,g⟩ := growth a.law a.zero a.strong
  filter_upwards [eventually_gt_atTop w] with c hc
  refine ⟨damped_int a.cont g hc,square_int a.cont g hc,fun y v f => ?_⟩
  rw [FreeMode.shift W _ 0,zero_sub,neg_neg]
  change Graph W 0 v.val (f - line c y • v).val ↔ _
  rw [a.graph,neg_sub]
  exact generator_iff a.law a.zero (fun x => a.strong x 0 (show (0:ℝ) ∈ Ici 0 from le_rfl))
    (vertical_integrable a.cont g hc y) f v

theorem Evolution.real (a : Evolution W U) :
    ∀ᶠ c : ℝ in atTop, Integrable (damped U c) ν ∧
      Resolves W (-(c:ℂ)) (∫ t, damped U c t ∂ν) := by
  filter_upwards [a.data] with c hc
  refine ⟨hc.1,?_⟩
  have t : Resolves W (-(c:ℂ)) (verticalInverse U c 0) := by
    simpa only [line,ofReal_zero,mul_zero,add_zero] using hc.2.2 0
  exact (congrArg (Resolves W (-(c:ℂ))) (real_inverse U c)).mpr t

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem real_trace (P : PartialTrace (plane h))
    (u : Evolution (Regular.matrix m a ξ) U) (v : Evolution (vacuum h m) V) :
    ∀ᶠ c : ℝ in atTop, Integrable (damped (U-V) c) ν ∧
      Tendsto (fun n => P.tr n (∫ t, damped (U-V) c t ∂ν)) atTop
        (𝓝 (-logDeriv (determinant m a ξ) (-(c:ℂ)))) := by
  have := Sheet.complete h
  filter_upwards [u.real,v.real,eventually_gt_atTop 0] with c p q hc
  have e : damped (U-V) c = fun t => damped U c t - damped V c t := by
    funext t
    simp only [damped,Pi.sub_apply,smul_sub]
  rw [e,integral_sub p.1 q.1]
  exact ⟨p.1.sub q.1,relative hm ha reg P hc p.2 q.2⟩

end Toda.Heat
