module

public import TodaWell.Spectrum
public import TodaWell.SpectrumBirman
public import TodaSector.Perturbation
public import Mathlib.Analysis.Normed.Operator.Compact.FredholmAlternative

/-! Nonnegative spectrum from an eigenvalue product. The count only needs
coverage of the nonzero eigenvalues, not the specific multiplicities. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Complex Set Toda.Generation Toda.Sector Toda.Channel

variable {F : Type} [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]

/-- Product data supplied by a Fredholm determinant on the auxiliary space. -/
def EigenProduct (K : F →L[ℂ] F) (δ : ℂ) : Prop :=
  Summable K.singularValue ∧ ∃ (ι : Type) (q : ι → ℂ),
    (∀ μ : ℂ, μ ≠ 0 → Module.End.HasEigenvalue K.toLinearMap μ → ∃ i, q i = μ) ∧
    HasProd (fun i => 1 + q i) δ

theorem product_unit {K : F →L[ℂ] F} {δ : ℂ} (p : EigenProduct K δ) (n : δ ≠ 0) :
    IsUnit (1 + K) := by
  obtain ⟨s,ι,q,c,h⟩ := p
  have k : IsCompactOperator K := ContinuousLinearMap.isCompactOperator_of_nuclearENorm_ne_top
    (K.nuclearENorm_ne_top_iff_summable.mpr s)
  rcases k.hasEigenvalue_or_mem_resolventSet (show (-1 : ℂ) ≠ 0 by simp) with e|e
  · obtain ⟨i,hi⟩ := c (-1) (by simp) e
    exact (n (h.unique (hasProd_zero_of_exists_eq_zero ⟨i,by simp [hi]⟩))).elim
  · rw [spectrum.mem_resolventSet_iff, ← IsUnit.neg_iff] at e
    simpa only [map_neg,map_one,neg_sub,sub_neg_eq_add,add_comm] using e

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  {P A B : E →ₗ.[ℂ] E} {V : ℝ → E →L[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E}
  {z : ℂ} {ι : Type} [Fintype ι] {m : ι → ℝ} {d : ℂ → ℂ}

theorem vacuum_resolvent (p : IsSelfAdjoint P) (lb : Floor P 0)
    (r : Realizes (graph P) B) (v : CZero (graph P) V) (hz : z ∉ positiveRay) :
    -z ∈ B.resolventSet := by
  have n : Numerical B 0 0 := by
    intro x _
    have e : graph P x (-B x) := (r _ _).mpr ⟨x.property,by rw [neg_neg]⟩
    obtain ⟨h,e⟩ := e
    rw [← e]
    have g := lb ⟨x,h⟩
    rw [zero_mul] at g
    exact ⟨g,abs_nonpos_iff.mpr (p.isFormalAdjoint.im_inner_self_apply ⟨x,h⟩)⟩
  apply outside_halfStrip n (left_exists r v)
  intro q
  exact hz ⟨z.re,q.1,Complex.ext rfl (by rw [ofReal_im]; exact
    (abs_nonpos_iff.mp q.2).symm)⟩

theorem product_spectrum (p : IsSelfAdjoint P) (lb : Floor P 0)
    (r : Realizes (graph P) B) (v : CZero (graph P) V)
    (q : Realizes (Riesz.shifted (graph P) L J) A)
    (C : ∀ i, Family (m i))
    (fac : Factorizes m (fun i => transmission (channels (C i))) d)
    (prod : ∀ w, physical m w → -w ∈ B.resolventSet →
      EigenProduct (L.comp ((R B w).comp J)) (d w)) :
    (-A).spectrum ⊆ positiveRay := by
  intro w hw
  by_contra hz
  have hb := vacuum_resolvent p lb r v hz
  have n := determinant_nonzero (X := fun i => transmission (channels (C i)))
    (fun i => level_hypotheses _) (fun i => bounded_level (C i)) fac hz
  have unit := product_unit (prod w (outside_physical m hz) hb) n
  have e := LinearPMap.mem_resolventSet_neg_iff.mpr (birman_resolvent r q hb unit)
  rw [neg_neg] at e
  exact ((LinearPMap.mem_spectrum_iff _ _).mp hw) e

end Toda.Well
