module

public import TodaAnalysis.JetsData
public import TodaAnalysis.Characteristic

/-! Pointwise equivalence with the differential version of eq-hirota-bilinear.
No logarithm or division by a tau function occurs here. -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
open Toda.Theta

variable {N : Type*} [Fintype N] [LinearOrder N] {h : ℕ} [NeZero h]
variable (m : ℝ) (a : N → ZMod h) (θ ξ : N → ℂ)

def tauN (x t : ℝ) := row (coeffs m a θ ξ x t) 1

theorem raw_space (r : Finset N → ℂ) (x t : ℝ) (j : ZMod h) :
    HasDerivAt (fun y => row (coeffs m a θ ξ y t) r j)
      (row (coeffs m a θ ξ x t) (r * slopes (rateX m a θ)) j) x := by
  have e (y : ℝ) : moved (coeffs m a θ ξ 0 t) (rateX m a θ) y =
      coeffs m a θ ξ y t := by
    simpa only [moved_zero, zero_add, sub_zero] using spacetime m a θ ξ 0 t y 0
  simpa only [e] using row_diff (coeffs m a θ ξ 0 t) (rateX m a θ) r j x

theorem raw_time (r : Finset N → ℂ) (x t : ℝ) (j : ZMod h) :
    HasDerivAt (fun s => row (coeffs m a θ ξ x s) r j)
      (-row (coeffs m a θ ξ x t) (r * slopes (rateT m a θ)) j) t := by
  have e (s : ℝ) : moved (coeffs m a θ ξ x 0) (rateT m a θ) (-s) =
      coeffs m a θ ξ x s := by
    simpa only [moved_zero, add_zero, zero_sub, neg_neg] using spacetime m a θ ξ x 0 0 (-s)
  have d : HasDerivAt (fun y : ℝ => -y) (-1) t := (hasDerivAt_id' t).neg
  simpa only [e, Function.comp_def, neg_smul, one_smul] using
    (row_diff (coeffs m a θ ξ x 0) (rateT m a θ) r j (-t)).scomp t d

theorem bilinear_iff (x t : ℝ) :
    let c := coeffs m a θ ξ x t
    let p := slopes (rateX m a θ)
    let q := slopes (rateT m a θ)
    bilinear m (row c 1) (row c p + row c q) (row c p - row c q)
      (row c (p*p) - row c (q*q)) ↔
    ∀ j, Toda.Classical.bilinear (fun y => tauN m a θ ξ y t j) x -
        Toda.Classical.bilinear (fun s => tauN m a θ ξ x s j) t =
      (m:ℂ)^2 * (tauN m a θ ξ x t j ^ 2 - tauN m a θ ξ x t (j-1) * tauN m a θ ξ x t (j+1)) := by
  intro c p q
  apply forall_congr'
  intro j
  have dx : deriv (fun y => tauN m a θ ξ y t j) =
      fun y => row (coeffs m a θ ξ y t) p j := by
    funext y
    simpa only [one_mul, tauN, p] using (raw_space m a θ ξ 1 y t j).deriv
  have dt : deriv (fun s => tauN m a θ ξ x s j) =
      fun s => -row (coeffs m a θ ξ x s) q j := by
    funext s
    simpa only [one_mul, tauN, q] using (raw_time m a θ ξ 1 x s j).deriv
  have dtt : HasDerivAt (fun s => -row (coeffs m a θ ξ x s) q j)
      (row c (q*q) j) t := by
    simpa only [neg_neg, Pi.neg_def, q, c] using (raw_time m a θ ξ q x t j).neg
  unfold Toda.Classical.bilinear
  rw [dx, dt, (raw_space m a θ ξ p x t j).deriv, dtt.deriv]
  simp only [tauN, Pi.add_apply, Pi.sub_apply, c, p, q]
  ring_nf

end Toda.Hirota
