module

public import TodaResolvent.RieszLocal
public import Mathlib.Analysis.InnerProductSpace.Projection.Basic
public import Mathlib.Analysis.Normed.Operator.Compact.FiniteDimension
public import Mathlib.Analysis.Normed.Module.FiniteDimension

/-! Orthogonal approximation of a compact operator supplies the correction in the local analytic Fredholm theorem. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]

open Module
variable {A : ℂ → E →L[ℂ] E} {z : ℂ}

theorem compression (K : E →L[ℂ] E) (h : IsCompactOperator K) :
    ∃ (U : Submodule ℂ E) (_ : FiniteDimensional ℂ U) (D : E →L[ℂ] U),
      IsUnit (1 + K + U.subtypeL.comp D) := by
  obtain ⟨s,c,p⟩ := h.image_closedBall_subset_compact 1
  obtain ⟨t,_,f,q⟩ := finite_approx_of_totallyBounded c.totallyBounded (1/2) (by norm_num)
  let U := Submodule.span ℂ t
  have : FiniteDimensional ℂ U := FiniteDimensional.span_of_finite ℂ f
  let P := U.orthogonalProjectionOnto.comp K
  have b : ‖K - U.subtypeL.comp P‖ ≤ 1/2 := by
    apply ContinuousLinearMap.opNorm_le_of_unit_norm (by norm_num)
    intro x hx
    obtain ⟨y,hy,d⟩ := Set.mem_iUnion₂.mp (q (p ⟨x,by simp [hx],rfl⟩))
    change ‖K x - U.starProjection (K x)‖ ≤ 1/2
    rw [← dist_eq_norm,U.dist_starProjection_eq_infDist]
    exact (infDist_le_dist_of_mem (show y ∈ U from Submodule.subset_span hy)).trans
      (mem_ball.mp d).le
  refine ⟨U,inferInstance,-P,?_⟩
  have e : 1 + K + U.subtypeL.comp (-P) = 1 - -(K - U.subtypeL.comp P) := by
    rw [ContinuousLinearMap.comp_neg,sub_neg_eq_add,← sub_eq_add_neg,add_sub_assoc]
  rw [e]
  exact (Units.oneSub _ (by rw [norm_neg]; exact b.trans_lt (by norm_num))).isUnit

theorem compact_inverse (a : AnalyticAt ℂ A z)
    (h : ∃ᶠ w in 𝓝[≠] z, IsUnit (A w)) (c : IsCompactOperator (A z - 1 : E →L[ℂ] E)) :
    Regular A z := by
  obtain ⟨U,fd,D,p⟩ := compression (A z - 1) c
  rw [add_comm (1 : E →L[ℂ] E), sub_add_cancel] at p
  let b := finBasis ℂ U
  let l := fun i => ((b.coord i).toContinuousLinearMap).comp D
  have e : U.subtypeL.comp D = ∑ i, (l i).smulRight (b i : E) := by
    ext x
    rw [sum_apply]
    simpa only [map_sum, map_smul] using! congrArg U.subtype (b.sum_repr (D x)).symm
  rw [e] at p
  exact local_inverse Finset.univ (fun i => (b i : E)) l a h p

end Toda.Riesz
