module

public import TodaAnalysis.StressDensity

/-! Comparison with the canonical densities of milestone 5. The choice
of logarithms is arbitrary and the derivatives refer to local branches. -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
open Complex
variable {h : ℕ} [NeZero h]

def cyclicField (β : ℝ) (Y : ZMod h → ℂ) (j : ZMod h) :=
  I / β * (Y j - Y (j-1))

omit [NeZero h] in
theorem field_jet (β : ℝ) (Y : ℝ → ZMod h → ℂ) (P : ZMod h → ℂ) (x : ℝ)
    (d : ∀ j, HasDerivAt (fun y => exp (Y y j)) (P j) x)
    (r : ∀ j, DifferentiableAt ℝ (fun y => Y y j) x) (j : ZMod h) :
    HasDerivAt (fun y => cyclicField β (Y y) j)
      (cyclicField β (P / (fun i => exp (Y x i))) j) x := by
  have dy (i : ZMod h) :
      HasDerivAt (fun y => Y y i) (P i / exp (Y x i)) x := by
    have di := (r i).hasDerivAt
    rw [(d i).unique di.cexp, mul_div_cancel_left₀ _ (exp_ne_zero _)]
    exact di
  exact ((dy j).sub (dy (j-1))).const_mul _

theorem canonical_potential (T Y : ZMod h → ℂ) (m β : ℝ) (hb : β ≠ 0)
    (e : ∀ j, exp (Y j) = T j) :
    Toda.Theta.potential Toda.Classical.root (fun _ => 1) m β (cyclicField β Y) =
      (∑ j, potential m T j) / β^2 := by
  have b : (β:ℂ) ≠ 0 := ofReal_ne_zero.mpr hb
  have eq (j : ZMod h) :
      I * β * ∑ i, ((Toda.Classical.root j i : ℝ):ℂ) * cyclicField β Y i =
      Y (j-1) + Y (j+1) - 2 * Y j := by
    have cast (i : ZMod h) : ((Toda.Classical.root j i : ℝ) : ℂ) =
        Toda.Classical.root j i := by
      simp [Toda.Classical.root, Pi.single_apply]
      split_ifs <;> simp
    simp only [cast]
    rw [show ∑ i, Toda.Classical.root j i * cyclicField β Y i =
      cyclicField β Y j - cyclicField β Y (j+1) from Toda.Classical.root_dot _ _]
    simp only [cyclicField, add_sub_cancel_right]
    field_simp
    linear_combination (2*Y j - Y (j-1) - Y (j+1))*I_sq
  rw [Toda.Theta.potential, Finset.mul_sum, Finset.sum_div]
  refine Finset.sum_congr rfl (fun j _ => ?_)
  rw [eq, exp_sub, exp_add, two_mul, exp_add, e, e, e, ofReal_one, one_mul, potential,
    pow_two (T j)]
  ring

theorem canonical (T P Q Y : ZMod h → ℂ) (m β : ℝ) (hb : β ≠ 0)
    (e : ∀ j, exp (Y j) = T j) :
    let x := cyclicField β Y
    let s := cyclicField β (P/T)
    let t := -(cyclicField β (Q/T))
    Toda.Theta.energy Toda.Classical.root (fun _ => 1) m β x t s =
      scaledEnergy m T P Q / β^2 ∧
    Toda.Theta.momentum t s = scaledMomentum T P Q / β^2 := by
  intro x s t
  have shift (f : ZMod h → ℂ) : ∑ i, f i = ∑ j, f (j+1) :=
    (Equiv.sum_comp (Equiv.addRight 1) f).symm
  have ds (j : ZMod h) : s (j+1) = I/β * gradient T P j := by
    simp [s, cyclicField, gradient]
  have dt (j : ZMod h) : t (j+1) = -(I/β * gradient T Q j) := by
    simp [t, cyclicField, gradient]
  constructor
  · unfold Toda.Theta.energy x
    rw [canonical_potential _ _ _ _ hb e]
    conv_rhs => rw [scaledEnergy, Finset.sum_add_distrib, add_div]
    congr 1
    rw [shift (fun j => t j ^ 2 + s j ^ 2), Finset.sum_div, Finset.sum_div]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [dt, ds, neg_sq, mul_pow, mul_pow, div_pow, I_sq]
    ring
  · rw [Toda.Theta.momentum, shift (fun j => t j * s j), ← Finset.sum_neg_distrib,
      scaledMomentum, Finset.sum_div]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [dt, ds, neg_mul, neg_neg, mul_mul_mul_comm, ← pow_two, div_pow, I_sq]
    ring

end Toda.Hirota
