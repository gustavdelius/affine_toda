module

public import TodaAnalysis.StressCanonical
public import TodaAnalysis.JetsBilinear
public import Mathlib.Analysis.SpecialFunctions.Complex.LogDeriv

/-! Differentiate the actual fields at any regular point, including when
a tau lies on the branch cut of the principal logarithm. Choose a value Y
there, and take a principal logarithm only of a ratio near one. -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
open Complex
variable {h : ℕ}

def lift (T Y W : ZMod h → ℂ) (j : ZMod h) := Y j + log (W j / T j)

theorem lift_exp (T Y W : ZMod h → ℂ) (e : ∀ j, exp (Y j) = T j)
    (j : ZMod h) (hj : W j ≠ 0) : exp (lift T Y W j) = W j := by
  have ht : T j ≠ 0 := by rw [← e]; exact exp_ne_zero _
  rw [lift, exp_add, e, exp_log (div_ne_zero hj ht), mul_div_cancel₀ _ ht]

theorem lift_at (T Y : ZMod h → ℂ) (reg : ∀ j, T j ≠ 0) : lift T Y T = Y := by
  funext j
  simp [lift, reg]

theorem lift_deriv (β : ℝ) (W : ℝ → ZMod h → ℂ) (Y P : ZMod h → ℂ) (x : ℝ)
    (reg : ∀ j, W x j ≠ 0) (d : ∀ j, HasDerivAt (fun y => W y j) (P j) x) (j : ZMod h) :
    HasDerivAt (fun y => cyclicField β (lift (W x) Y (W y)) j)
      (cyclicField β (P / W x) j) x := by
  have dy (i : ZMod h) :
      HasDerivAt (fun y => lift (W x) Y (W y) i) (P i / W x i) x := by
    have r : W x i / W x i ∈ slitPlane := by
      rw [div_self (reg i)]
      exact one_mem_slitPlane
    have f := (((d i).div_const (W x i)).clog_real r).const_add (Y i)
    rw [div_self (reg i), div_one] at f
    exact f
  exact ((dy j).sub (dy (j-1))).const_mul _

variable {N : Type*} [Fintype N] [LinearOrder N] [NeZero h]

theorem canonical_solitons (m β : ℝ) (hb : β ≠ 0) (a : N → ZMod h) (θ ξ : N → ℂ)
    (x t : ℝ) (Y : ZMod h → ℂ) (e : ∀ j, exp (Y j) = tauN m a θ ξ x t j) :
    let c := coeffs m a θ ξ x t
    let T := tauN m a θ ξ x t
    let P := row c (Toda.Theta.slopes (rateX m a θ))
    let Q := row c (Toda.Theta.slopes (rateT m a θ))
    let φ := fun y s => cyclicField β (lift T Y (tauN m a θ ξ y s))
    let dx := fun j => deriv (fun y => φ y t j) x
    let dt := fun j => deriv (fun s => φ x s j) t
    Toda.Theta.energy Toda.Classical.root (fun _ => 1) m β (φ x t) dt dx =
      scaledEnergy m T P Q / β^2 ∧
    Toda.Theta.momentum dt dx = scaledMomentum T P Q / β^2 := by
  intro c T P Q φ dx dt
  have reg (j : ZMod h) : T j ≠ 0 := by
    unfold T
    rw [← e]
    exact exp_ne_zero _
  have X : dx = cyclicField β (P/T) := by
    funext j
    exact (lift_deriv β (fun y => tauN m a θ ξ y t) Y P x reg
      (fun i => by simpa only [tauN, P, c, one_mul] using raw_space m a θ ξ 1 x t i) j).deriv
  have S : dt = -cyclicField β (Q/T) := by
    funext j
    have r := (lift_deriv β (tauN m a θ ξ x) Y (-Q) t reg
      (fun i => by simpa only [tauN, Q, c, Pi.neg_apply, one_mul] using raw_time m a θ ξ 1 x t i) j).deriv
    rw [show dt j = cyclicField β (-Q/T) j from r]
    simp only [cyclicField, Pi.div_apply, Pi.neg_apply, neg_div]
    ring
  have value : φ x t = cyclicField β Y := by
    change cyclicField β (lift T Y T) = _
    rw [lift_at T Y reg]
  rw [X, S, value]
  exact canonical T P Q Y m β hb e

end Toda.Hirota
