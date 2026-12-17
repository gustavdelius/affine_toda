module

public import LeeYang.Blocks

/-! Reflection in the local spectral coordinate. Identities hold on punctured
neighbourhoods, so the assigned value of a quotient at a pole plays no role. -/
@[expose] public section
noncomputable section
namespace Toda.Threshold
open Filter Topology

variable {f g : ℂ → ℂ} {p : ℂ}

/-- Opposite orders, including the case of a threshold. -/
theorem paired (hf : MeromorphicAt f p) (hg : MeromorphicAt g (-p))
    (hx : ∀ᶠ k in 𝓝[≠] p, f k * g (-k) = 1) :
    meromorphicOrderAt f p + meromorphicOrderAt g (-p) = 0 := by
  have ha : AnalyticAt ℂ (fun k : ℂ => -k) p := analyticAt_id.neg
  have hd : deriv (fun k : ℂ => -k) p ≠ 0 := by
    have h : HasDerivAt (fun k : ℂ => -k) (-1) p := (hasDerivAt_id' p).neg
    rw [h.deriv]
    exact neg_ne_zero.mpr one_ne_zero
  have hc : MeromorphicAt (g ∘ (fun k => -k)) p := hg.comp_analyticAt ha
  have he : f * (g ∘ (fun k => -k)) =ᶠ[𝓝[≠] p] fun _ => 1 := hx
  have e := meromorphicOrderAt_congr he
  rw [meromorphicOrderAt_mul hf hc, meromorphicOrderAt_comp_of_deriv_ne_zero ha hd,
    meromorphicOrderAt_const, ite_eq_right one_ne_zero] at e
  exact e

theorem opposite (hf : MeromorphicAt f 0) (hg : MeromorphicAt g 0)
    (hx : ∀ᶠ k in 𝓝[≠] (0 : ℂ), f k * g (-k) = 1) :
    ∃ n : ℤ, meromorphicOrderAt f 0 = n ∧ meromorphicOrderAt g 0 = (-n : ℤ) := by
  have h := paired hf (g := g) (by simpa) hx
  rw [neg_zero] at h
  cases e : meromorphicOrderAt f 0 with
  | top => simp [e] at h
  | coe n =>
    cases d : meromorphicOrderAt g 0 with
    | top => simp [d] at h
    | coe m =>
      have hm : n + m = 0 := by simpa [e, d, ← WithTop.coe_add] using h
      exact ⟨n, rfl, congrArg (fun k : ℤ => (k : WithTop ℤ)) (by omega : m = -n)⟩

theorem regular (hf : MeromorphicAt f 0)
    (hx : ∀ᶠ k in 𝓝[≠] (0 : ℂ), f k * f (-k) = 1) :
    meromorphicOrderAt f 0 = 0 := by
  obtain ⟨n, e, d⟩ := opposite hf hf hx
  have hn : n = -n := WithTop.coe_inj.mp (e.symm.trans d)
  have hz : n = 0 := by omega
  simpa [hz] using e

private theorem reverse_limit {a : ℂ} (h : Tendsto f (𝓝[≠] 0) (𝓝 a)) :
    Tendsto (fun k : ℂ => f (-k)) (𝓝[≠] 0) (𝓝 a) := by
  have hn : Tendsto (fun k : ℂ => -k) (𝓝[≠] 0) (𝓝[≠] 0) := by
    apply tendsto_nhdsWithin_iff.mpr
    refine ⟨?_, ?_⟩
    · simpa using (tendsto_nhdsWithin_of_tendsto_nhds (s := {0}ᶜ)
        (continuous_neg.tendsto (0 : ℂ)))
    · filter_upwards [self_mem_nhdsWithin] with k hk
      exact neg_ne_zero.mpr hk
  exact h.comp hn

/-- For a meromorphic representative the sign belongs to the removable limit. -/
theorem self_limit (hf : MeromorphicAt f 0)
    (hx : ∀ᶠ k in 𝓝[≠] (0 : ℂ), f k * f (-k) = 1) :
    Tendsto f (𝓝[≠] 0) (𝓝 1) ∨ Tendsto f (𝓝[≠] 0) (𝓝 (-1)) := by
  obtain ⟨a, _, h⟩ := tendsto_ne_zero_of_meromorphicOrderAt_eq_zero hf (regular hf hx)
  have e : a*a = 1 := tendsto_nhds_unique_of_eventuallyEq
    (h.mul (reverse_limit h)) tendsto_const_nhds hx
  rcases mul_self_eq_one_iff.mp e with rfl | rfl
  · exact Or.inl h
  · exact Or.inr h

theorem self_value (hf : AnalyticAt ℂ f 0)
    (hx : ∀ᶠ k in 𝓝[≠] (0 : ℂ), f k * f (-k) = 1) : f 0 = 1 ∨ f 0 = -1 := by
  have h : Tendsto f (𝓝[≠] 0) (𝓝 (f 0)) := hf.continuousAt.continuousWithinAt
  exact (self_limit hf.meromorphicAt hx).imp (tendsto_nhds_unique h) (tendsto_nhds_unique h)

variable {ι : Type*} [Fintype ι] (X : ι → ℂ → ℂ)

/-- Index by the channels of one mass. The conjugation permutation may have fixed points. -/
theorem level_product (c : Equiv.Perm ι)
    (hx : ∀ i, ∀ᶠ k in 𝓝[≠] p, X i k * X (c i) (-k) = 1) :
    ∀ᶠ k in 𝓝[≠] p, (∏ i, X i k) * (∏ i, X i (-k)) = 1 := by
  filter_upwards [eventually_all.mpr hx] with k hk
  rw [← Equiv.prod_comp c (fun i => X i (-k)), ← Finset.prod_mul_distrib]
  exact Finset.prod_eq_one fun i _ => hk i

theorem level_regular (c : Equiv.Perm ι) (hm : ∀ i, MeromorphicAt (X i) 0)
    (hx : ∀ i, ∀ᶠ k in 𝓝[≠] (0 : ℂ), X i k * X (c i) (-k) = 1) :
    meromorphicOrderAt (fun k => ∏ i, X i k) 0 = 0 ∧
      ∑ i, meromorphicOrderAt (X i) 0 = 0 := by
  have m : MeromorphicAt (fun k => ∏ i, X i k) 0 := by
    exact MeromorphicAt.fun_prod (fun i _ => hm i)
  have e := regular m (level_product X c hx)
  exact ⟨e, (meromorphicOrderAt_fun_prod (fun i _ => hm i)).symm.trans e⟩

/-- The finite-product step of the net count. Both the determinant factorization
and the identification of its order with algebraic multiplicity are inputs. -/
theorem net_count (d : ℂ → ℂ) (m : ℕ) (hX : ∀ i, MeromorphicAt (X i) p)
    (hd : d =ᶠ[𝓝[≠] p] fun k => ∏ i, X i k) (hm : meromorphicOrderAt d p = m) :
    (m : WithTop ℤ) = ∑ i, meromorphicOrderAt (X i) p := by
  rw [← hm, meromorphicOrderAt_congr hd, meromorphicOrderAt_fun_prod (fun i _ => hX i)]

end Toda.Threshold
