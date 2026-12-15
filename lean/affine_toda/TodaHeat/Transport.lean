module

public import TodaHeat.Resolvent
public import TodaHeat.PhaseControl
public import Mathlib.Analysis.Normed.Operator.Mul

/-! Transport of a relative inverse along the physical sheet. -/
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

variable {V W : Potential h} {z w : ℂ} {R S A B : Op h}

theorem Resolves.change (r : Resolves V z R) (a : Resolves V w A) :
    (1 + (z-w) • R) * A = R := by
  ext1 f
  have g := (FreeMode.shift V w z _ _).mp ((a _ f).mpr rfl)
  have e := (r _ (f - (z-w) • A f)).mp g
  rw [map_sub,map_smul] at e
  change A f + (z-w) • R (A f) = R f
  exact (sub_eq_iff_eq_add.mp e).symm

theorem Resolves.right (r : Resolves V z R) (a : Resolves V w A) :
    A * (1 + (z-w) • R) = R := by
  ext1 f
  have g := (FreeMode.shift V z w _ _).mp ((r _ f).mpr rfl)
  have e := (a _ (f - (w-z) • R f)).mp g
  have p : (w-z) • R f = -((z-w) • R f) := by
    rw [← neg_sub z w]
    exact _root_.neg_smul (z-w) (R f)
  rw [p,sub_neg_eq_add] at e
  exact e

theorem transport (r : Resolves V z R) (a : Resolves V w A)
    (u : Resolves W z S) (b : Resolves W w B) :
    R - S = (1 + (z-w) • R) * (A-B) * (1 + (z-w) • S) := by
  ext1 f
  let v := 1 + (z-w) • R
  let t := 1 + (z-w) • S
  change R f - S f = v (A (t f) - B (t f))
  have p : v (A (t f)) = R (t f) := DFunLike.congr_fun (r.change a) _
  have q : B (t f) = S f := DFunLike.congr_fun (u.right b) _
  rw [map_sub,p,q]
  change R f - S f = R (f + (z-w) • S f) - (S f + (z-w) • R (S f))
  rw [map_add,map_smul,add_sub_add_right_eq_sub]

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem control (P : PartialTrace (plane h)) (hs : 0 < s)
    (r : Resolves (Regular.matrix m a ξ) (-(s:ℂ)) R)
    (u : Resolves (vacuum h m) (-(s:ℂ)) S) : Controlled P (R-S) := by
  have := Sheet.complete h
  have := finite hm ha
  obtain ⟨A',B',p,q,k,g⟩ := resolvents hm ha reg hs
  rw [r.unique p,u.unique q]
  obtain ⟨C,c,d⟩ := controlled P k (waves hm ha reg hs) g
  refine ⟨C,c,fun X Y => ?_⟩
  obtain ⟨⟨v,t⟩,b⟩ := d X Y
  rw [← neg_sub B' A',mul_neg,neg_mul]
  have e (n : ℕ) := map_neg (P.tr n) (X * (B'-A') * Y)
  simp only [e,norm_neg]
  exact ⟨⟨-v,t.neg⟩,b⟩

end Toda.Heat
