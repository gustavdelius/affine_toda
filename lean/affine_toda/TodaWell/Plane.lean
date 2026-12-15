module

public import TodaSchatten.Result

@[expose] public section
noncomputable section
namespace Toda.Well

theorem two_sum {F : Type} [AddCommMonoid F] (f : ZMod 2 → F) :
    ∑ i, f i = f 0 + f 1 := by
  rw [show (Finset.univ : Finset (ZMod 2)) = {0,1} by decide]
  simp

theorem two_cases (j : ZMod 2) : j = 0 ∨ j = 1 := by revert j; decide

end Toda.Well
