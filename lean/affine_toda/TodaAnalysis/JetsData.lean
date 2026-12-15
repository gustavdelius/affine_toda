module

public import TodaAnalysis.Modes

/-! The normalized cyclic N-soliton coefficients and their transport along
characteristics. A positive time translation multiplies by exp(−q t). -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
open Complex Toda.Classical Toda.Theta

variable {N : Type*} {h : ℕ} [NeZero h]

omit [NeZero h] in
theorem translate (c : ZMod h → Finset N → ℂ) (p q : N → ℂ) (x y z : ℝ) :
    moved (moved (moved c p x) (p-q) y) (p+q) z =
      moved (moved c p (x+y+z)) q (z-y) := by
  funext j s
  simp only [moved, move, slopes, Pi.add_apply, Pi.sub_apply, Finset.sum_add_distrib,
    Finset.sum_sub_distrib, mul_assoc, ← exp_add, ofReal_add, ofReal_sub]
  congr 2
  ring

def rateX (m : ℝ) (a : N → ZMod h) (θ : N → ℂ) (i : N) :=
  (particleMass m (a i) : ℂ) * cosh (θ i)

def rateT (m : ℝ) (a : N → ZMod h) (θ : N → ℂ) (i : N) :=
  (particleMass m (a i) : ℂ) * sinh (θ i)

def interaction (a b : ZMod h) (z : ℂ) :=
  (cosh z - cos ((angle a:ℂ) - angle b)) / (cosh z - cos ((angle a:ℂ) + angle b))

variable [LinearOrder N]

def interactions (a : N → ZMod h) (θ : N → ℂ) (s : Finset N) :=
  ∏ i ∈ s, ∏ k ∈ s with i < k, interaction (a i) (a k) (θ i - θ k)

/-- The terms in eq-n-soliton, before summing over all subsets. -/
def coeffs (m : ℝ) (a : N → ZMod h) (θ ξ : N → ℂ) (x t : ℝ) (j : ZMod h) (s : Finset N) :=
  interactions a θ s * ∏ i ∈ s, wave (a i) j * pulse (a i) m (θ i) (ξ i) x t

theorem coeffs_empty (m : ℝ) (a : N → ZMod h) (θ ξ : N → ℂ) (x t : ℝ) (j : ZMod h) :
    coeffs m a θ ξ x t j ∅ ≠ 0 := by simp [coeffs, interactions]

theorem coeffs_full [Fintype N] (m : ℝ) (a : N → ZMod h) (θ ξ : N → ℂ) (x t : ℝ)
    (hi : interactions a θ Finset.univ ≠ 0) (j : ZMod h) :
    coeffs m a θ ξ x t j Finset.univ ≠ 0 := by
  refine mul_ne_zero hi (Finset.prod_ne_zero_iff.mpr ?_)
  intro i _
  exact mul_ne_zero (phase_ne _) (exp_ne_zero _)

theorem spacetime (m : ℝ) (a : N → ZMod h) (θ ξ : N → ℂ) (x t u v : ℝ) :
    moved (moved (coeffs m a θ ξ x t) (rateX m a θ) u) (rateT m a θ) v =
      coeffs m a θ ξ (x+u) (t-v) := by
  funext j s
  simp only [moved, move, coeffs, slopes, Finset.sum_mul, exp_sum, mul_assoc,
    ← Finset.prod_mul_distrib]
  apply congrArg (interactions a θ s * ·)
  refine Finset.prod_congr rfl ?_
  intro i _
  simp only [pulse, rateX, rateT, mul_assoc, ← exp_add, ofReal_add, ofReal_sub]
  congr 2
  ring

end Toda.Hirota
