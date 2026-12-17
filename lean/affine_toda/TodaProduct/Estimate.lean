module

public import TodaProduct.Growth

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

variable {ι : Type} {σ : ι → ℝ} {f : ℂ → ℂ}

/-- Absorb a single factor at an arbitrarily small exponential rate. -/
theorem factor_estimate {d x a : ℝ} (hd : 0 < d) (hx : 0 ≤ x) (ha : 0 ≤ a) :
    1 + x * a ≤ Real.exp (a / d + d * x) := by
  rw [Real.exp_add]
  calc
    _ ≤ (a / d + 1) * (d * x + 1) := by
      have h : a/d * (d*x) = x*a := by field_simp
      nlinarith [div_nonneg ha hd.le, mul_nonneg hd.le hx]
    _ ≤ _ := mul_le_mul (Real.add_one_le_exp _) (Real.add_one_le_exp _)
      (by positivity) (Real.exp_pos _).le

theorem finite_estimate (p : ∀ i, 0 ≤ σ i) {d x : ℝ} (hd : 0 < d) (hx : 0 ≤ x)
    (s : Finset ι) :
    ∏ i ∈ s, (1 + x * σ i) ≤
      Real.exp ((∑ i ∈ s, σ i) / d + s.card * d * x) := by
  rw [mul_assoc,← nsmul_eq_mul,← Finset.sum_const,Finset.sum_div,← Finset.sum_add_distrib,
    Real.exp_sum]
  exact Finset.prod_le_prod₀ (fun i _ => add_nonneg zero_le_one (mul_nonneg hx (p i)))
    (fun i _ => factor_estimate hd hx (p i))

theorem tail_estimate (p : ∀ i, 0 ≤ σ i) {x : ℝ} (hx : 0 ≤ x) (s : Finset ι) :
    ∏ i ∈ s, (1 + x * σ i) ≤ Real.exp (x * ∑ i ∈ s, σ i) := by
  rw [Finset.mul_sum, Real.exp_sum]
  exact Finset.prod_le_prod₀ (fun i _ => add_nonneg zero_le_one (mul_nonneg hx (p i)))
    (fun i _ => by rw [add_comm]; exact Real.add_one_le_exp _)

/-- A finite head absorbs half the exponential budget. For every larger
finite set, the sum of the remaining masses costs at most the other half. -/
theorem estimate (p : ∀ i, 0 ≤ σ i) (h : Summable σ) {ε : ℝ} (he : 0 < ε) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ᶠ s : Finset ι in atTop, ∀ x : ℝ, 0 ≤ x →
      ∏ i ∈ s, (1 + x * σ i) ≤ Real.exp (C + ε * x) := by
  obtain ⟨t,ht⟩ := (h.hasSum.eventually (lt_mem_nhds
    (sub_lt_self (∑' i, σ i) (half_pos he)))).exists
  let d := ε / 2 / (t.card + 1 : ℝ)
  have hd : 0 < d := by unfold d; positivity
  have dc : (t.card:ℝ) * d ≤ ε / 2 := by
    have eq : ((t.card:ℝ)+1) * d = ε / 2 := by unfold d; field_simp
    linarith
  refine ⟨(∑ i ∈ t, σ i) / d,div_nonneg (Finset.sum_nonneg (fun i _ => p i)) hd.le,?_⟩
  filter_upwards [eventually_ge_atTop t] with s sub
  intro x hx
  have small : ∑ i ∈ s \ t, σ i ≤ ε / 2 := by
    have a := h.sum_le_tsum s (fun i _ => p i)
    rw [← Finset.sum_sdiff sub] at a
    change (∑' i, σ i) - ε/2 < ∑ i ∈ t, σ i at ht
    linarith
  rw [← Finset.prod_sdiff sub]
  refine (mul_le_mul (tail_estimate p hx _) (finite_estimate p hd hx _)
    (Finset.prod_nonneg fun i _ => add_nonneg zero_le_one (mul_nonneg hx (p i)))
    (Real.exp_pos _).le).trans ?_
  rw [← Real.exp_add,Real.exp_le_exp]
  linarith [mul_le_mul_of_nonneg_left small hx,mul_le_mul_of_nonneg_right dc hx]

theorem minimal_limit (p : ∀ i, 0 ≤ σ i) (h : Summable σ)
    (a : ∀ z, ∃ u : Finset ι → ℂ, Tendsto u atTop (𝓝 (f z)) ∧
      ∀ s : Finset ι, ‖u s‖ ≤ ∏ i ∈ s, (1 + ‖z‖ * σ i)) : Minimal f := by
  intro ε he
  obtain ⟨C,c,b⟩ := estimate p h he
  refine ⟨C,c,fun z => ?_⟩
  obtain ⟨u,t,g⟩ := a z
  exact le_of_tendsto t.norm (b.mono fun s hs => (g s).trans (hs _ (norm_nonneg z)))

end Toda.ProdDet
