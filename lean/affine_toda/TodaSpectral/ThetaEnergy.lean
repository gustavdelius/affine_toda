module

public import TodaSpectral.Theta

/-! The boundary calculation in prp-hirota-energy. On a fixed time slice,
coefficients absorb the phases, position shifts, time factors and interactions.
The sum ranges over all subsets of constituents. -/
@[expose] public section
noncomputable section
namespace Toda.Theta
open Complex Filter Topology MeasureTheory

section Dominance
variable {K : Type*} [Fintype K]

def exponentialSum (a c : K → ℂ) (x : ℝ) := ∑ i, c i * exp (a i * x)

theorem derivative_sum (a c : K → ℂ) (x : ℝ) :
    HasDerivAt (exponentialSum a c) (exponentialSum a (fun i => c i * a i) x) x := by
  unfold exponentialSum
  refine HasDerivAt.fun_sum ?_
  intro i _
  simpa only [ofReal_one, mul_one, mul_assoc, mul_comm (a i) (exp _)] using
    ((((hasDerivAt_id' x).ofReal_comp).const_mul (a i)).cexp.const_mul (c i))

theorem leading (a c : K → ℂ) (p : K) (l : Filter ℝ)
    (dom : ∀ i, i ≠ p → Tendsto (fun x => (a i - a p).re * x) l atBot) :
    Tendsto (fun x : ℝ => exponentialSum a c x / exp (a p * x)) l (𝓝 (c p)) := by
  classical
  have lim (i : K) : Tendsto (fun x : ℝ => c i * exp (a i * x) / exp (a p * x))
      l (𝓝 (if i = p then c p else 0)) := by
    by_cases e : i = p
    · subst i
      simpa only [ite_true, mul_div_cancel_right₀ _ (exp_ne_zero _)] using
        (tendsto_const_nhds (x := c p) (f := l))
    · rw [ite_eq_right e]
      have h : Tendsto (fun x : ℝ => exp ((a i - a p) * x)) l (𝓝 0) := by
        refine tendsto_exp_comap_re_atBot.comp (f := fun x : ℝ => (a i - a p) * x) ?_
        rw [tendsto_comap_iff]
        simpa only [Function.comp_def, mul_re, ofReal_re, ofReal_im, mul_zero, sub_zero]
          using dom i e
      simpa only [mul_zero, sub_mul, exp_sub, ← mul_div_assoc] using h.const_mul (c i)
  simp only [exponentialSum, Finset.sum_div]
  simpa using tendsto_finsetSum Finset.univ (fun i _ => lim i)

theorem leading_ratio (a c b : K → ℂ) (p : K) (l : Filter ℝ) (hp : c p ≠ 0)
    (dom : ∀ i, i ≠ p → Tendsto (fun x => (a i - a p).re * x) l atBot) :
    Tendsto (fun x => exponentialSum a (fun i => c i * b i) x / exponentialSum a c x)
      l (𝓝 (b p)) := by
  have r := (leading a (fun i => c i * b i) p l dom).div (leading a c p l dom) hp
  simpa only [Pi.div_def, div_div_div_cancel_right₀ (exp_ne_zero _), mul_div_cancel_left₀ _ hp] using r

end Dominance

variable {N J : Type*} [Fintype N] [Fintype J]

def slopes (a : N → ℂ) (s : Finset N) := ∑ i ∈ s, a i

/-- bᵢ = mᵢ cosh θᵢ for the x jet, bᵢ = mᵢ sinh θᵢ for minus the t jet. -/
def jet (a b : N → ℂ) (c : Finset N → ℂ) (x : ℝ) :=
  exponentialSum (slopes a) (fun s => c s * slopes b s) x / exponentialSum (slopes a) c x

theorem jet_limits (a b : N → ℂ) (c : Finset N → ℂ)
    (ha : ∀ i, 0 < (a i).re) (hc : c ∅ ≠ 0) (hd : c Finset.univ ≠ 0) :
    Tendsto (jet a b c) atBot (𝓝 0) ∧ Tendsto (jet a b c) atTop (𝓝 (∑ i, b i)) := by
  constructor
  · have e : (0 : ℂ) = slopes b ∅ := by simp [slopes]
    rw [e]
    refine leading_ratio (slopes a) c (slopes b) ∅ atBot hc ?_
    intro s hs
    refine (tendsto_const_mul_atBot_of_pos ?_).mpr tendsto_id
    simp only [slopes, Finset.sum_empty, sub_zero, re_sum]
    exact Finset.sum_pos (fun i _ => ha i) (Finset.nonempty_iff_ne_empty.mpr hs)
  · refine leading_ratio (slopes a) c (slopes b) Finset.univ atTop hd ?_
    intro s hs
    refine (tendsto_const_mul_atBot_of_neg ?_).mpr tendsto_id
    rw [sub_re, sub_neg]
    simp only [slopes, re_sum]
    obtain ⟨i, hi⟩ : ∃ i, i ∉ s := by
      by_contra! h
      exact hs (Finset.eq_univ_of_forall h)
    exact Finset.sum_lt_sum_of_subset (Finset.subset_univ s) (Finset.mem_univ i) hi (ha i)
      (fun k _ _ => (ha k).le)

def boundary (a b : N → ℂ) (c : J → Finset N → ℂ) (γ : ℝ) (x : ℝ) :=
  (γ : ℂ) * ∑ j, jet a b (c j) x

/-- Explicit inputs are integrability and the total-derivative identity.
No assumption on the limits of the logarithmic derivatives is needed. -/
theorem boundary_integral (a b : N → ℂ) (c : J → Finset N → ℂ) (γ : ℝ)
    (ha : ∀ i, 0 < (a i).re) (hc : ∀ j, c j ∅ ≠ 0) (hd : ∀ j, c j Finset.univ ≠ 0)
    (ρ : ℝ → ℂ) (hi : Integrable ρ) (d : ∀ x, HasDerivAt (boundary a b c γ) (ρ x) x) :
    (∫ x, ρ x) = (γ : ℂ) * Fintype.card J * ∑ i, b i := by
  have h := fun j => jet_limits a b (c j) ha (hc j) (hd j)
  have left := (tendsto_finsetSum Finset.univ (fun j _ => (h j).1)).const_mul (γ:ℂ)
  have right := (tendsto_finsetSum Finset.univ (fun j _ => (h j).2)).const_mul (γ:ℂ)
  rw [integral_of_hasDerivAt_of_tendsto d hi left right]
  simp [nsmul_eq_mul, mul_assoc]

theorem hirota_charge (m : N → ℝ) (θ : N → ℂ) (c : J → Finset N → ℂ) (β : ℝ)
    (hm : ∀ i, 0 < m i) (ha : ∀ i, 0 < (cosh (θ i)).re)
    (hc : ∀ j, c j ∅ ≠ 0) (hd : ∀ j, c j Finset.univ ≠ 0)
    (f : ℂ → ℂ) (ρ : ℝ → ℂ) (hi : Integrable ρ)
    (d : ∀ x, HasDerivAt (boundary (fun i => (m i:ℂ)*cosh (θ i))
      (fun i => (m i:ℂ)*f (θ i)) c (2/β^2)) (ρ x) x) :
    (∫ x, ρ x) = chargeSum (fun i => 2/β^2 * Fintype.card J * m i) θ f := by
  have pos (i : N) : 0 < ((m i:ℂ)*cosh (θ i)).re := by
    simpa only [mul_re, ofReal_re, ofReal_im, zero_mul, sub_zero] using mul_pos (hm i) (ha i)
  rw [boundary_integral _ _ c (2/β^2) pos hc hd ρ hi d, chargeSum, Finset.mul_sum]
  simp only [ofReal_mul, ofReal_natCast, mul_assoc]

end Toda.Theta
