module

public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Analysis.Normed.Operator.Compact.FiniteDimension
public import Mathlib.Analysis.Normed.Module.FiniteDimension

/-! The trace hypotheses needed at an isolated eigenvalue. The space of
traceable operators may carry a stronger norm than the operator norm. -/
@[expose] public section
noncomputable section
namespace Toda.Trace
open Module
variable {E T : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  [NormedAddCommGroup T] [NormedSpace ℂ T]

structure Model (T E : Type*) [NormedAddCommGroup E] [NormedSpace ℂ E]
    [NormedAddCommGroup T] [NormedSpace ℂ T] where
  op : T →L[ℂ] (E →L[ℂ] E)
  tr : T →L[ℂ] ℂ
  injective : Function.Injective op
  compact : ∀ a, IsCompactOperator (op a)
  rankOne : ∀ (u : E) (l : E →L[ℂ] ℂ), ∃ a, (∀ x, op a x = l x • u) ∧ tr a = l u

def image (P : E →L[ℂ] E) := LinearMap.range P.toLinearMap

theorem fixed {P : E →L[ℂ] E} (h : ∀ x, P (P x) = P x) (y : image P) :
    P y = y := by
  obtain ⟨x,hx⟩ := y.property
  change P x = y.val at hx
  rw [← hx, h]

theorem finite {P : E →L[ℂ] E} (h : ∀ x, P (P x) = P x) (hc : IsCompactOperator P) :
    FiniteDimensional ℂ (image P) := by
  let L := P.codRestrict (image P) fun x => ⟨x,rfl⟩
  have e : L ∘ P ∘ (image P).subtypeL = id := by
    funext x
    apply Subtype.ext
    exact (h x).trans (fixed h x)
  apply FiniteDimensional.of_isCompactOperator_id
  rw [← e]
  exact (hc.comp_clm (image P).subtypeL).clm_comp L

theorem rank (M : Model T E) (a : T) (h : ∀ x, M.op a (M.op a x) = M.op a x) :
    M.tr a = (finrank ℂ (image (M.op a)) : ℂ) := by
  let P := M.op a
  have := finite h (M.compact a)
  let b := finBasis ℂ (image P)
  let L := P.codRestrict (image P) fun x => ⟨x,rfl⟩
  let l := fun i => ((b.coord i).toContinuousLinearMap).comp L
  choose A op tr using fun i => M.rankOne (b i : E) (l i)
  have e : a = ∑ i, A i := by
    apply M.injective
    rw [map_sum]
    ext x
    rw [sum_apply]
    simp only [op]
    exact (show P x = ∑ i, l i x • (b i : E) by
      simpa only [map_sum, map_smul] using! congrArg (image P).subtype (b.sum_repr (L x)).symm)
  have t (i) : M.tr (A i) = 1 := by
    rw [tr]
    have f : L (b i) = b i := Subtype.ext (fixed h _)
    change b.coord i (L (b i)) = 1
    rw [f]
    simp
  exact (congrArg M.tr e).trans (by rw [map_sum]; simp [t, P])

end Toda.Trace
