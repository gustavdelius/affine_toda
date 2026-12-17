module

public import TodaSchatten.Model

/-! The relative resolvents and heat operators on the zero-sum Hilbert
space are in Schatten class one. Their Hilbert traces agree with the
determinant derivative and with each of the three heat formulas. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Filter Topology
open scoped InnerProductSpace
open Toda.Heat (Op Resolves vacuum)
open Toda.Generation (solitonHeat vacuumHeat)
variable {h : ℕ} [NeZero h] {m s t : ℝ} {a : ZMod h} {ξ : ℂ}
variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem resolvent_trace (hs : 0 < s) :
    ∃ R S : Op h, Resolves (Regular.matrix m a ξ) (-(s:ℂ)) R ∧
      Resolves (vacuum h m) (-(s:ℂ)) S ∧
      HasTrace (liftOp R - liftOp S) (-logDeriv (CyclicLimit.determinant m a ξ) (-(s:ℂ))) := by
  obtain ⟨R,S,p,q,d⟩ := Heat.resolvent_trace hm ha reg hs
  exact ⟨R,S,p,q,relative_trace d⟩

def difference (t : ℝ) :=
  liftOp (solitonHeat hm ha reg t) - liftOp (vacuumHeat h m t)

variable (ht : 0 < t)
include ht

theorem cyclic : HasTrace (difference hm ha reg t) (Heat.heat m a t) :=
  relative_trace (Generation.cyclic hm ha reg ht)

theorem continuum : HasTrace (difference hm ha reg t) (Phase.spectral m a t) :=
  relative_trace (Generation.continuum hm ha reg ht)

theorem error_function :
    HasTrace (difference hm ha reg t)
      (↑(∑ M ∈ Phase.masses h m, ∑ w ∈ Phase.widths m a M,
        (Phase.order m a M (Phase.point (M*w)) : ℝ) *
          Real.exp (-t*M^2*(1-w^2)) * Gauss.erf (M*w*Real.sqrt t)) : ℂ) :=
  relative_trace (Generation.error_function hm ha reg ht)

theorem trace_class : Summable (difference hm ha reg t).singularValue :=
  (cyclic hm ha reg ht).singular

theorem heat_trace : trace (difference hm ha reg t) = Heat.heat m a t :=
  (cyclic hm ha reg ht).value

theorem basis_sum {ι : Type} (b : HilbertBasis ι ℂ (HilbertPlane h)) :
    HasSum (fun i => ⟪b i,difference hm ha reg t (b i)⟫_ℂ) (Heat.heat m a t) :=
  (cyclic hm ha reg ht).basis b

theorem shift_independent {η : ℂ} (q : ∀ j x, Cyclic.single m a η j x ≠ 0) :
    HasTrace (liftOp (solitonHeat hm ha reg t) - liftOp (solitonHeat hm ha q t)) 0 :=
  relative_trace (Generation.shift_independent hm ha reg ht q)

end Toda.Schatten
