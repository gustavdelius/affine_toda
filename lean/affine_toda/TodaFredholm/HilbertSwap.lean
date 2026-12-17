module

public import TodaFredholm.Atom
public import TodaFredholm.Hilbert

/-! Sylvester's determinant identity. The finite determinants of the
rank-one expansion of UV are the ordinary basis sections of VU. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter InnerProductSpace
open scoped _root_.Classical

variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  [SecondCountableTopology E] [SecondCountableTopology F]
  {U : E →L[ℂ] F} {V : F →L[ℂ] E}

theorem hs_sylvester (u : HS U) (v : HS V) :
    Det.detOneAdd (U.comp V) = Det.detOneAdd (V.comp U) := by
  obtain ⟨ι, b, _⟩ := exists_hilbertBasis ℂ E
  obtain ⟨s, h⟩ := hs_expansion u v b
  refine Det.NuclearLimit.det ⟨ι, fun i => U (b i), fun i => V.adjoint (b i),
    Det.basis_countable b, s, h, ?_⟩
  simp only [ContinuousLinearMap.adjoint_inner_left]
  exact section_limit (hs_product v u) b

end Toda.Fred
