module

public import Mathlib.Analysis.InnerProductSpace.l2Space

/-! Contractions onto finite coordinate subspaces converge strongly
to the identity for every Hilbert basis. -/
@[expose] public section
noncomputable section
namespace Toda.Feature
open Filter Topology

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    {β : Type} (e : HilbertBasis β ℂ E)

def proj (s : Finset β) (x : E) := ∑ j : s, inner ℂ (e j) x • e j

theorem proj_eq (s : Finset β) (x : E) :
    proj e s x = ∑ j ∈ s, inner ℂ (e j) x • e j :=
  s.sum_coe_sort (fun j => inner ℂ (e j) x • e j)

theorem proj_norm (s : Finset β) (x : E) : ‖proj e s x‖ ≤ ‖x‖ := by
  apply le_of_sq_le_sq _ (norm_nonneg _)
  rw [proj_eq,← inner_self_eq_norm_sq (𝕜 := ℂ),
    e.orthonormal.inner_sum (fun j => inner ℂ (e j) x) (fun j => inner ℂ (e j) x),map_sum]
  simp_rw [← RCLike.inner_apply',inner_self_eq_norm_sq]
  exact e.orthonormal.sum_inner_products_le x

theorem proj_limit (x : E) : Tendsto (fun s => proj e s x) atTop (𝓝 x) := by
  simp_rw [proj_eq,← e.repr_apply_apply]
  exact e.hasSum_repr x

end Toda.Feature
