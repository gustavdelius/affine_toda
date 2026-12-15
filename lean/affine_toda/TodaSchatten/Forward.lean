module

public import TodaHeat.PhaseClass
public import TauCeti.Analysis.OperatorIdeal.ApproximationNumber.Schmidt
public import TauCeti.Analysis.OperatorIdeal.Nuclear.Basic
public import TauCeti.Analysis.InnerProductSpace.OrthogonalFamily

/-! Finite partial isometries test the sums of the Schmidt coefficients.
The operator-norm expansion then gives finite nuclear gauge. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open InnerProductSpace
open scoped InnerProductSpace ENNReal
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
variable {ι : Type} {e f : ι → E} {σ : ι → ℝ} {A : E →L[ℂ] E}

theorem test_norm [Fintype ι] (he : Orthonormal ℂ e) (hf : Orthonormal ℂ f) :
    ‖∑ i, (innerSL ℂ (f i)).smulRight (e i)‖ ≤ 1 := by
  refine ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun x => ?_
  simp only [one_mul,sum_apply,ContinuousLinearMap.smulRight_apply,
    innerSL_apply_apply]
  apply le_of_sq_le_sq _ (norm_nonneg _)
  rw [TauCeti.norm_sum_sq_eq_sum_norm_sq_of_pairwise_inner_eq_zero (𝕜 := ℂ)]
  · simp only [norm_smul,he.norm_eq_one,mul_one]
    exact hf.sum_inner_products_le x
  · intro i _ j _ hij
    rw [inner_smul_left,inner_smul_right,he.inner_eq_zero hij,mul_zero,mul_zero]

theorem schmidt_apply (he : Orthonormal ℂ e)
    (hs : HasSum (fun i => (σ i : ℂ) • rankOne ℂ (f i) (e i)) A) (i : ι) :
    A (e i) = (σ i : ℂ) • f i := by
  classical
  let L : (E →L[ℂ] E) →L[ℂ] E := ContinuousLinearMap.apply ℂ E (e i)
  have h := hs.map L L.continuous
  change HasSum (fun j => ((σ j : ℂ) • rankOne ℂ (f j) (e j)) (e i)) (A (e i)) at h
  have u := h.unique (hasSum_single i (fun j hj => by
    simp [rankOne_apply,he.inner_eq_zero hj]))
  simpa [he.norm_eq_one] using u

theorem schmidt_bound (ha : Heat.TraceClass A) (he : Orthonormal ℂ e)
    (hf : Orthonormal ℂ f)
    (hs : HasSum (fun i => (σ i : ℂ) • rankOne ℂ (f i) (e i)) A) :
    ∃ C : ℝ, ∀ s : Finset ι, ∑ i ∈ s, σ i ≤ C := by
  classical
  obtain ⟨C,hC⟩ := ha
  refine ⟨C,fun s => ?_⟩
  let u := (Fintype.equivFin s).symm
  let g : Fin (Fintype.card s) → ι := fun j => (u j).val
  have hg : Function.Injective g := Subtype.val_injective.comp u.injective
  have p := hC _ (e ∘ g) (fun i => innerSL ℂ (f (g i)))
    (test_norm (he.comp g hg) (hf.comp g hg))
  have k : ∑ j, σ (g j) = ∑ i ∈ s, σ i :=
    (Equiv.sum_comp u (fun i : s => σ i.val)).trans (s.sum_coe_sort σ)
  have d (i : ι) : ⟪f i,f i⟫_ℂ = 1 := by simp [hf.norm_eq_one]
  simp only [Function.comp_apply,innerSL_apply_apply,schmidt_apply he hs,inner_smul_right,
    d,mul_one,← Complex.ofReal_sum,k,Complex.norm_real] at p
  exact (le_abs_self _).trans p

variable [CompleteSpace E]

theorem forward (ha : Heat.TraceClass A) (hc : IsCompactOperator A) :
    A.nuclearENorm ≠ ⊤ := by
  obtain ⟨ι,e,f,σ,_,he,hf,hσ,_,hs,_⟩ := hc.exists_orthonormal_hasSum_rankOne
  obtain ⟨C,hC⟩ := schmidt_bound (σ := σ) ha he hf hs
  refine ne_of_lt (lt_of_le_of_lt (ContinuousLinearMap.nuclearENorm_le_tsum_of_hasSum hs)
    (lt_of_le_of_lt ?_ (ENNReal.ofReal_lt_top (r := C))))
  apply CompleteLattice.summable.tsum_le_of_sum_le
  intro s
  refine le_trans ?_ (ENNReal.ofReal_le_ofReal (hC s))
  rw [ENNReal.ofReal_sum_of_nonneg (fun i _ => (hσ i).le)]
  refine Finset.sum_le_sum fun i _ => le_of_eq ?_
  rw [ContinuousLinearMap.nuclearENorm_smul,rankOne_def,ContinuousLinearMap.nuclearENorm_smulRight,
    hf.eNorm_eq_one,← ofReal_norm (innerSL ℂ (e i)),innerSL_apply_norm,he.norm_eq_one,ENNReal.ofReal_one,
    mul_one,mul_one,← ofReal_norm]
  change ENNReal.ofReal ‖(σ i : ℂ)‖ = ENNReal.ofReal (σ i)
  rw [Complex.norm_real,Real.norm_of_nonneg (hσ i).le]

end Toda.Schatten
