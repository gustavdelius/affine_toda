module

public import TodaSchatten.Trace
public import TodaResolvent.Trace

/-! An idempotent with a Hilbert trace has finite rank and its trace is
that rank. The idempotent need not be an orthogonal projection. -/
@[expose] public section
noncomputable section
namespace Toda.Mult
open Module

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [SecondCountableTopology E] {P : E →L[ℂ] E} {a : ℂ}

theorem projection_rank (h : ∀ x, P (P x) = P x) (t : Schatten.HasTrace P a) :
    FiniteDimensional ℂ (Trace.image P) ∧ a = (finrank ℂ (Trace.image P) : ℂ) := by
  have f := Trace.finite h t.compact
  refine ⟨f,?_⟩
  let b := finBasis ℂ (Trace.image P)
  let L := P.codRestrict (Trace.image P) fun x => ⟨x,rfl⟩
  let l := fun i => ((b.coord i).toContinuousLinearMap).comp L
  let u := fun i => (b i : E)
  have e : HasSum (fun i => (l i).smulRight (u i)) P := by
    suffices s : ∑ i, (l i).smulRight (u i) = P by
      have hsum := hasSum_fintype (fun i => (l i).smulRight (u i))
      rw [s] at hsum
      exact hsum
    ext1 x
    rw [sum_apply]
    simp only [ContinuousLinearMap.smulRight_apply]
    simpa only [map_sum,map_smul] using! congrArg (Trace.image P).subtype (b.sum_repr (L x))
  have d (i) : l i (u i) = 1 := by
    have q : L (b i) = b i := Subtype.ext (Trace.fixed h _)
    change b.coord i (L (b i)) = 1
    rw [q]
    simp
  have tr : Schatten.HasTrace P (∑' i, l i (u i)) := by
    refine (Schatten.trace_iff (ContinuousLinearEquiv.refl ℂ E) (B := P)).mpr
      ⟨Schatten.singular_iff.mpr t.singular,?_⟩
    exact Schatten.series_limit (x := u) (v := l) e (hasSum_fintype _).summable
  rw [← t.value,tr.value,tsum_fintype]
  simp [d]

end Toda.Mult
