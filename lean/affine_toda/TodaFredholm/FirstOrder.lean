module

public import TodaWell.SpectrumSupport

/-! Finite divisors suffice to recover the signed order on the physical
sheet. A punctured neighborhood avoids every bad momentum, with no
restriction on the location of the roots. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Complex Set Filter Topology Toda.Channel

variable {ι : Type} [Fintype ι] {m : ι → ℝ} {X : ι → ℂ → ℂ} {d : ℂ → ℂ} {z : ℂ}

theorem level_punctured {Y : ℂ → ℂ} {M : ℝ} (lev : RationalLevel Y)
    (s : (M : ℂ)^2-z ∈ slitPlane) :
    ∀ᶠ w in 𝓝[≠] z, (M : ℂ)^2-w ∈ slitPlane ∧ Y (momentum M w) ≠ 0 := by
  obtain ⟨S,n,h⟩ := lev.factors
  have p : ∀ᶠ w in 𝓝 z, (M : ℂ)^2-w ∈ slitPlane :=
    (show Continuous (fun w : ℂ => (M : ℂ)^2-w) by fun_prop).continuousAt.eventually
      (isOpen_slitPlane.eventually_mem s)
  have u : ∀ᶠ w in 𝓝[≠] z, ∀ b : S, w ≠ (b : ℂ)^2 + (M : ℂ)^2 := by
    refine eventually_all.mpr fun b => ?_
    by_cases r : z = (b : ℂ)^2 + (M : ℂ)^2
    · rw [← r]
      exact self_mem_nhdsWithin
    · exact (continuousAt_id.eventually_ne r).filter_mono nhdsWithin_le_nhds
  filter_upwards [p.filter_mono nhdsWithin_le_nhds, u] with w hw hu
  refine ⟨hw, (factor_deriv h _ ?_).2.1⟩
  intro e
  exact hu ⟨_, e⟩ (sub_eq_iff_eq_add.mp (momentum_sq hw).symm)

theorem physical_order (lev : ∀ i, RationalLevel (X i)) (fac : Factorizes m X d)
    (s : physical m z) (a : AnalyticAt ℂ d z) :
    meromorphicOrderAt d z = ∑ i, meromorphicOrderAt (X i) (momentum (m i) z) := by
  have g (i : ι) : AnalyticAt ℂ (momentum (m i)) z :=
    analyticAt_const.mul ((analyticAt_const.sub analyticAt_id).cpow analyticAt_const (s i))
  have e (i : ι) : MeromorphicAt (X i ∘ momentum (m i)) z := by
    obtain ⟨_,_,h⟩ := (lev i).factors
    exact (factor_mero h _).comp_analyticAt (g i)
  have t : meromorphicOrderAt d z = ∑ i, meromorphicOrderAt (X i ∘ momentum (m i)) z := by
    apply Jost.product_order a.meromorphicAt e
    filter_upwards [eventually_all.mpr (fun i => level_punctured (lev i) (s i))] with w hw
    exact fun _ => fac w (fun i => (hw i).1) (fun i => (hw i).2)
  rw [t]
  refine Finset.sum_congr rfl fun i _ => meromorphicOrderAt_comp_of_deriv_ne_zero (g i) ?_
  rw [(momentum_deriv (s i)).deriv]
  exact div_ne_zero I_ne_zero (mul_ne_zero two_ne_zero (slitPlane_ne_zero (.inl (right_sqrt (s i)))))

end Toda.Fred
