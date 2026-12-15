module

public import TodaGeneration.Existence
public import TodaHeat.Result

/-! The heat traces of the actual graph-generated semigroups. No heat
operator, decay estimate or trace hypothesis is required from the caller. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
open Toda.Heat (Potential Op Resolves Evolution vacuum)
open Toda.Modal (plane)
open Toda.WeakDomain (Graph State)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}
variable {U V : ℝ → Op h} {W : Potential h}

private theorem subtract_common {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
    (L : E →L[ℂ] ℂ) (x y z : E) :
    L (x-z) - L (y-z) = L (x-y) := by
  rw [map_sub L x z, map_sub L y z, map_sub L x y, sub_sub_sub_cancel_right]

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

variable {t : ℝ} (ht : 0 < t)
include ht

theorem cyclic :
    Heat.HasTrace (solitonHeat hm ha reg t - vacuumHeat h m t) (Heat.heat m a t) :=
  Heat.cyclic hm ha reg (soliton_solution hm ha reg) (vacuum_solution h m) ht

theorem continuum :
    Heat.HasTrace (solitonHeat hm ha reg t - vacuumHeat h m t) (Phase.spectral m a t) :=
  Heat.continuum hm ha reg (soliton_solution hm ha reg) (vacuum_solution h m) ht

theorem error_function :
    Heat.HasTrace (solitonHeat hm ha reg t - vacuumHeat h m t)
      (↑(∑ M ∈ Phase.masses h m, ∑ w ∈ Phase.widths m a M,
        (Phase.order m a M (Phase.point (M*w)) : ℝ) *
          Real.exp (-t*M^2*(1-w^2)) * Gauss.erf (M*w*Real.sqrt t)) : ℂ) :=
  Heat.error_function hm ha reg (soliton_solution hm ha reg) (vacuum_solution h m) ht

theorem trace_class :
    Heat.TraceClass (solitonHeat hm ha reg t - vacuumHeat h m t) :=
  (cyclic hm ha reg ht).1

theorem shift_independent {η : ℂ} (q : ∀ j x, Cyclic.single m a η j x ≠ 0) :
    Heat.HasTrace (solitonHeat hm ha reg t - solitonHeat hm ha q t) 0 := by
  have l := (cyclic hm ha reg ht).2
  have r := (cyclic hm ha q ht).2
  have e (P : Heat.PartialTrace (plane h)) :
      Tendsto (fun n => P.tr n (solitonHeat hm ha reg t - solitonHeat hm ha q t)) atTop (𝓝 0) := by
    have p := (l P).sub (r P)
    rw [sub_self] at p
    apply p.congr'
    refine Eventually.of_forall fun n => ?_
    exact subtract_common (P.tr n) (solitonHeat hm ha reg t) (solitonHeat hm ha q t)
      (vacuumHeat h m t)
  exact ⟨Heat.class_of_limit (Heat.planeTrace h) e,e⟩

end Toda.Generation
