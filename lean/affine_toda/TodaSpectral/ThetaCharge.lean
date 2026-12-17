module

public import TodaSpectral.ThetaConvergence

/-! Canonical densities enter through their total-derivative identities.
Convergence and elimination of the time-slice coefficients follow in Lean. -/
@[expose] public section
noncomputable section
namespace Toda.Theta
open Complex MeasureTheory
open scoped ComplexConjugate

variable {N J : Type*} [Fintype N] [Fintype J]

theorem jet_integrable (a b : N → ℂ) (c : Finset N → ℂ)
    (ha : ∀ i, 0 < (a i).re) (hc : c ∅ ≠ 0) (hd : c Finset.univ ≠ 0)
    (reg : ∀ x, exponentialSum (slopes a) c x ≠ 0) :
    Integrable (deriv (jet a b c)) := by
  refine ratio_integrable (slopes a) (fun s => c s * slopes b s) c ∅ Finset.univ hc hd reg ?_ ?_
  · intro s hs
    simp only [slopes, Finset.sum_empty, sub_zero, re_sum]
    exact Finset.sum_pos (fun i _ => ha i) (Finset.nonempty_iff_ne_empty.mpr hs)
  · intro s hs
    rw [sub_re, sub_neg]
    simp only [slopes, re_sum]
    obtain ⟨i, hi⟩ : ∃ i, i ∉ s := by
      by_contra! h
      exact hs (Finset.eq_univ_of_forall h)
    exact Finset.sum_lt_sum_of_subset (Finset.subset_univ s) (Finset.mem_univ i) hi (ha i)
      (fun k _ _ => (ha k).le)

theorem boundary_converges (a b : N → ℂ) (c : J → Finset N → ℂ) (γ : ℝ)
    (ha : ∀ i, 0 < (a i).re) (hc : ∀ j, c j ∅ ≠ 0) (hd : ∀ j, c j Finset.univ ≠ 0)
    (reg : ∀ j x, exponentialSum (slopes a) (c j) x ≠ 0)
    (ρ : ℝ → ℂ) (d : ∀ x, HasDerivAt (boundary a b c γ) (ρ x) x) :
    Integrable ρ := by
  have e : ρ = fun x => (γ:ℂ) * ∑ j, deriv (jet a b (c j)) x := by
    funext x
    apply (d x).unique
    apply HasDerivAt.const_mul
    refine HasDerivAt.fun_sum ?_
    intro j _
    have h := (derivative_sum (slopes a) (fun s => c j s * slopes b s) x).fun_div
      (derivative_sum (slopes a) (c j) x) (reg j x)
    exact h.differentiableAt.hasDerivAt
  rw [e]
  exact (integrable_finsetSum Finset.univ (fun j _ =>
    jet_integrable a b (c j) ha (hc j) (hd j) (reg j))).const_mul (γ:ℂ)

/-- Energy and momentum are obtained by taking f = cosh and sinh respectively. -/
theorem hirota_integral (m : N → ℝ) (θ : N → ℂ) (c : J → Finset N → ℂ) (β : ℝ)
    (hm : ∀ i, 0 < m i) (ha : ∀ i, 0 < (cosh (θ i)).re)
    (hc : ∀ j, c j ∅ ≠ 0) (hd : ∀ j, c j Finset.univ ≠ 0)
    (reg : ∀ j x, exponentialSum (slopes (fun i => (m i:ℂ)*cosh (θ i))) (c j) x ≠ 0)
    (f : ℂ → ℂ) (ρ : ℝ → ℂ)
    (d : ∀ x, HasDerivAt (boundary (fun i => (m i:ℂ)*cosh (θ i))
      (fun i => (m i:ℂ)*f (θ i)) c (2/β^2)) (ρ x) x) :
    Integrable ρ ∧
      (∫ x, ρ x) = chargeSum (fun i => 2/β^2 * Fintype.card J * m i) θ f := by
  have pos (i : N) : 0 < ((m i:ℂ)*cosh (θ i)).re := by
    simpa only [mul_re, ofReal_re, ofReal_im, zero_mul, sub_zero] using mul_pos (hm i) (ha i)
  have h := boundary_converges _ _ c (2/β^2) pos hc hd reg ρ d
  exact ⟨h, hirota_charge m θ c β hm ha hc hd f ρ h d⟩

end Toda.Theta
