module

public import TauCeti.LinearAlgebra.RootSystem.AffineCartanMatrix

@[expose] public section

/-! Book conventions for every untwisted finite irreducible input covered by
Tau Ceti. In the book Cartan rows index coroots, hence the transpose. -/
open Matrix
noncomputable section
namespace Toda.Classical

variable {ι R M N : Type*} [CommRing R] [AddCommGroup M] [Module R M] [AddCommGroup N]
  [Module R N] {P : RootPairing ι R M N} [CharZero R] [Finite ι] [Nonempty ι] (b : P.Base)

theorem kac_labels :
    ∑ j : Option b.support, b.affineMarks j • P.root (b.affineSimpleRootIndex j) = 0 := by
  rw [Fintype.sum_option]
  simp only [RootPairing.Base.affineMarks_none, one_smul,
    RootPairing.Base.affineSimpleRootIndex_none, RootPairing.Base.affineSimpleRootIndex_some]
  rw [← b.root_highestRoot_eq_sum_affineMarks]
  simp

variable [P.IsCrystallographic]

def cartanBook := b.affineCartanMatrixᵀ

theorem cartan_marks : cartanBook b *ᵥ b.affineMarks = 0 := by
  rw [cartanBook, Matrix.mulVec_transpose]
  exact b.affineMarks_vecMul_affineCartanMatrix

theorem normalized_marks [IsDomain R] [P.IsReduced] [P.IsIrreducible] :
    b.affineMarks none = 1 ∧ (∀ j, 0 < b.affineMarks j) ∧
      ∑ j, b.affineMarks j = b.height b.highestRoot + 1 :=
  ⟨b.affineMarks_none, b.affineMarks_pos, b.sum_affineMarks⟩

end Toda.Classical
