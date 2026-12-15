module

public import TodaSheet.WeightBase
public import TodaSheet.ModeDiff

@[expose] public section
noncomputable section
namespace Toda.Weight
open Filter MeasureTheory Toda.WeakDomain Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} {a : ZMod h} {m : ℝ} {ξ : ℂ}

variable [NeZero h]

theorem range_plane {B : Aux m a →L[ℂ] State (ZMod h)}
    (b : ∀ g i, ∀ᵐ x : ℝ, B g i x =
      ∑ j : Fin h, Physical.delta m a ξ i (ZMod.finEquiv h j) x * g (x,j)) :
    ∀ g, B g ∈ Modal.plane h := by
  intro g
  change ∑ i, B g i = 0
  apply Lp.ext
  filter_upwards [Lp.coeFn_fun_finsetSum Finset.univ (B g),ae_all_iff.mpr (b g),
    Lp.coeFn_zero ℂ 2 volume] with x s t r
  rw [s,r]
  simp_rw [t]
  rw [Finset.sum_comm]
  simp only [← Finset.sum_mul,FreeMode.delta_col,zero_mul,Finset.sum_const_zero,Pi.zero_apply]

end Toda.Weight
