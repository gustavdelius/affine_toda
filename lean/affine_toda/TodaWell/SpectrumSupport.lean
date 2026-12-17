module

public import TodaWell.SpectrumProduct
public import TodaFluctuation.JostGerm
public import Mathlib.Analysis.SpecialFunctions.Complex.Analytic

/-! A spectral point on the physical sheet must have a level with strictly
positive order. This avoids confusing a value assigned at a pole with a zero. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Complex Set Filter Topology Toda.Sector Toda.Channel Toda.Generation

variable {ι : Type} [Fintype ι] {m : ι → ℝ} {X : ι → ℂ → ℂ} {d : ℂ → ℂ} {z : ℂ}
  (lev : ∀ i, RationalLevel (X i)) (b : ∀ i, BoundedRoots (m i) (X i))
  (fac : Factorizes m X d)
include lev b fac

theorem physical_order (s : physical m z) (a : AnalyticAt ℂ d z) :
    meromorphicOrderAt d z = ∑ i, meromorphicOrderAt (X i) (momentum (m i) z) := by
  have g (i : ι) : AnalyticAt ℂ (momentum (m i)) z :=
    analyticAt_const.mul ((analyticAt_const.sub analyticAt_id).cpow analyticAt_const (s i))
  have e (i : ι) : MeromorphicAt (X i ∘ momentum (m i)) z := by
    obtain ⟨_,_,h⟩ := (lev i).factors
    exact (factor_mero h _).comp_analyticAt (g i)
  rw [Jost.product_order a.meromorphicAt e (Eventually.of_forall fun w hw =>
    fac w (outside_physical m (by rintro ⟨r,_,rfl⟩; exact hw (ofReal_im _)))
      (fun i => level_nonzero (lev i) (b i) (.inr (by
        rw [← ofReal_pow,sub_im,ofReal_im]; exact sub_ne_zero.mpr hw.symm))
        (by rintro ⟨r,_,rfl⟩; exact hw (ofReal_im _))))]
  refine Finset.sum_congr rfl fun i _ => meromorphicOrderAt_comp_of_deriv_ne_zero (g i) ?_
  rw [(momentum_deriv (s i)).deriv]
  exact div_ne_zero I_ne_zero (mul_ne_zero two_ne_zero (slitPlane_ne_zero (.inl (right_sqrt (s i)))))

theorem zero_support (hm : ∀ i, 0 < m i) (s : physical m z) (a : AnalyticAt ℂ d z)
    (n : d z = 0) :
    ∃ i, ∃ w : ℝ, 0 < w ∧ w ≤ 1 ∧ z = ↑((m i)^2*(1-w^2) : ℝ) ∧
      0 < meromorphicOrderAt (X i) (-I * ↑(m i*w)) := by
  have t : 0 < meromorphicOrderAt d z := by
    apply (tendsto_zero_iff_meromorphicOrderAt_pos a.meromorphicAt).mp
    simpa only [n] using a.continuousAt.continuousWithinAt (s := {z}ᶜ) |>.tendsto
  rw [physical_order lev b fac s a] at t
  obtain ⟨i,h⟩ : ∃ i, 0 < meromorphicOrderAt (X i) (momentum (m i) z) := by
    by_contra! v
    exact t.not_ge (Finset.sum_nonpos fun i _ => v i)
  obtain ⟨w,q,e⟩ := b i _ h.ne'
  have p : 0 < m i*w := by
    have u : sqrt ((m i:ℂ)^2-z) = ↑(m i*w) := mul_left_cancel₀ (neg_ne_zero.mpr I_ne_zero) e
    simpa only [u,ofReal_re] using right_sqrt (s i)
  refine ⟨i,w,pos_of_mul_pos_right p (hm i).le,(abs_le.mp q).2,?_,by rwa [← e]⟩
  have y := momentum_sq (s i)
  rw [e,mul_pow,neg_sq,I_sq,ofReal_mul,mul_pow] at y
  rw [ofReal_mul,ofReal_sub,ofReal_one,ofReal_pow,ofReal_pow]
  linear_combination -y

omit lev b fac in
theorem spectral_support {E F : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
    [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
    {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop}
    (r : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
    (C : ∀ i, Family (m i))
    (f : Factorizes m (fun i => transmission (channels (C i))) d)
    (hm : ∀ i, 0 < m i) (s : physical m z) (a : AnalyticAt ℂ d z)
    (v : -z ∈ B.resolventSet) (prod : EigenProduct (L.comp ((R B z).comp J)) (d z))
    (hz : z ∈ (-A).spectrum) :
    d z = 0 ∧ ∃ i, ∃ w : ℝ, 0 < w ∧ w ≤ 1 ∧ z = ↑((m i)^2*(1-w^2) : ℝ) ∧
      0 < meromorphicOrderAt (transmission (channels (C i))) (-I * ↑(m i*w)) := by
  have n : d z = 0 := by
    by_contra h
    have e := LinearPMap.mem_resolventSet_neg_iff.mpr
      (birman_resolvent r q v (product_unit prod h))
    rw [neg_neg] at e
    exact ((LinearPMap.mem_spectrum_iff _ _).mp hz) e
  exact ⟨n,zero_support (X := fun i => transmission (channels (C i)))
    (fun i => level_hypotheses _) (fun i => bounded_level (C i)) f hm s a n⟩

end Toda.Well
