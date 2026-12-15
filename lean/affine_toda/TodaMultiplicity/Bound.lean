module

public import TodaFredholm.Zeros
public import TodaSector.RectComparison

@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

open Toda.Sector (R)
open Toda.Generation (Realizes)
open Toda.Fred
variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop} {w z : ℂ}

/-- A trace-class resolvent difference is locally bounded in trace norm.
The comparison uses the two resolvents separately in the operator norm. -/
theorem local_bound (a : -z ∈ A.resolventSet) (b : -z ∈ B.resolventSet)
    (h : Summable (R B z - R A z).singularValue) :
    ∃ C : ℝ, ∀ᶠ y in 𝓝 z, (R B y - R A y).nuclearENorm.toReal ≤ C := by
  let M := max ‖R A z‖ ‖R B z‖ + 1
  have p : ‖R A z‖ < M := lt_add_of_le_of_pos (le_max_left _ _) zero_lt_one
  have q : ‖R B z‖ < M := lt_add_of_le_of_pos (le_max_right _ _) zero_lt_one
  let f := fun y : ℂ => (1 + ‖y-z‖ * M)^2 * (R B z - R A z).nuclearENorm.toReal
  have c : Continuous f := by unfold f; fun_prop
  refine ⟨f z + 1,?_⟩
  filter_upwards [free_near a,free_near b,
    (free_continuous a).norm.eventually (gt_mem_nhds p),
    (free_continuous b).norm.eventually (gt_mem_nhds q),
    c.continuousAt.eventually (gt_mem_nhds (lt_add_one (f z)))] with y ay by' pa pb t
  exact (Sector.comparison by' ay b a pb.le pa.le
    ((R B z - R A z).nuclearENorm_ne_top_iff_summable.mpr h)).2.trans t.le

end Toda.Mult
