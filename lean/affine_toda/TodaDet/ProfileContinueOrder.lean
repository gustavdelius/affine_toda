module

public import TodaDet.ProfileContinue
public import TodaNet.Count

/-! The Fredholm determinant detects precisely the physical eigenvalues on the sheet. -/
@[expose] public section
noncomputable section
namespace Toda.ExtendDet
open Filter Topology Complex Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
  (deep : ∀ᶠ t : ℝ in atTop, determinant m a ξ (-(t:ℂ)) =
    ∏ i : Particle h, Regular.X m a i.val (-(t:ℂ)))

include hm ha reg deep

theorem order (hz : z ∈ sheet h m) :
    analyticOrderAt (determinant m a ξ) z = Net.multiplicity m a ξ z := by
  have e : meromorphicOrderAt (determinant m a ξ) z = (Net.multiplicity m a ξ z : WithTop ℤ) :=
    (meromorphicOrderAt_congr (f₂ := fun w => ∏ i : Particle h, Regular.X m a i.val w)
      (germ hm ha reg deep hz)).trans (Net.net_count hm ha reg hz).2.2.symm
  rw [((exists_mesh hm ha reg).1 z hz).meromorphicOrderAt_eq] at e
  cases t : analyticOrderAt (determinant m a ξ) z
  · simp [t] at e
  · simp [t] at e
    exact congrArg Nat.cast e

theorem vanish (hz : z ∈ sheet h m) :
    determinant m a ξ z = 0 ↔ Net.eigenvalue m a ξ z := by
  obtain ⟨_,_,n,_,v⟩ := Net.classification hm ha reg hz
  rw [← ((exists_mesh hm ha reg).1 z hz).analyticOrderAt_ne_zero,order hm ha reg deep hz,n,v]
  simp

end Toda.ExtendDet
