module

public import TodaHeat.LaplaceTracePlane

/-! The operators defining the physical partial trace are finite-rank
projections in the Banach norm on the physical hyperplane. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Toda.Modal (plane)
variable {h : ℕ} [NeZero h] {β : Type} (e : HilbertBasis β ℂ WaveL2) (s : Finset β)

theorem cutoff_idempotent (x : plane h) :
    cutoff e s h (cutoff e s h x) = cutoff e s h x := by
  apply Subtype.ext
  rw [cutoff_apply,cutoff_apply]
  funext i
  simp_rw [Feature.proj_eq]
  refine Finset.sum_congr rfl fun j hj => ?_
  rw [e.orthonormal.inner_right_sum (fun k => inner ℂ (e k) (x.val i)) hj]

theorem cutoff_finite (h : ℕ) [NeZero h] :
    FiniteDimensional ℂ (LinearMap.range (cutoff e s h).toLinearMap) := by
  let g : ZMod h × s → plane h := fun p => column p.1 (e p.2)
  let W := Submodule.span ℂ (Set.range g)
  have w : FiniteDimensional ℂ W := FiniteDimensional.span_of_finite ℂ (Set.finite_range g)
  have l : LinearMap.range (cutoff e s h).toLinearMap ≤ W := by
    rintro _ ⟨x,rfl⟩
    change cutoff e s h x ∈ W
    simp only [cutoff,clip,sum_apply,ContinuousLinearMap.comp_apply,
      ContinuousLinearMap.smulRight_apply,map_sum,map_smul]
    refine W.sum_mem fun i _ => W.sum_mem fun j hj => W.smul_mem _ ?_
    exact Submodule.subset_span ⟨(i,⟨j,hj⟩),rfl⟩
  exact FiniteDimensional.of_injective (V₂ := W) (Submodule.inclusion l) (Submodule.inclusion_injective l)

theorem finite_sections (h : ℕ) [NeZero h] (n : ℕ) :
    FiniteDimensional ℂ (LinearMap.range ((planeTrace h).p n).toLinearMap) ∧
    ∀ x, (planeTrace h).p n ((planeTrace h).p n x) = (planeTrace h).p n x := by
  unfold planeTrace
  exact ⟨cutoff_finite _ _ h,cutoff_idempotent _ _⟩

end Toda.Heat
