module

public import TodaFredholm.Multiply
public import TodaFredholm.AtomRank

/-! The Fredholm alternative in terms of the intrinsic determinant. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    [SecondCountableTopology E] {A : E →L[ℂ] E}

theorem det_unit (h : Summable A.singularValue) : Det.detOneAdd A ≠ 0 ↔ IsUnit (1 + A) :=
  det_unit_of_mul h (fun _ => det_mul h)

end Toda.Fred
