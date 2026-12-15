module

public import TodaSchatten.Trace
public import TauCeti.Analysis.InnerProductSpace.HilbertSchmidt.Columns

/-! Products of Hilbert–Schmidt maps between different spaces. The expansion
in the intermediate space converges absolutely in nuclear norm. Exchanging the
two sums of matrix coefficients proves cyclicity of the ordinary trace. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open InnerProductSpace
open scoped InnerProductSpace ENNReal

variable {E F G : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [NormedAddCommGroup F] [InnerProductSpace ℂ F]
    [NormedAddCommGroup G] [InnerProductSpace ℂ G]
    {U : E →L[ℂ] F} {V : F →L[ℂ] E} {ι κ : Type}

def HS (U : E →L[ℂ] F) : Prop :=
  ∀ {ι : Type} (b : HilbertBasis ι ℂ E), Summable fun i => ‖U (b i)‖ ^ 2

theorem hs_energy (u : HS U) (b : HilbertBasis ι ℂ E) : U.hilbertSchmidtEnergy b ≠ ∞ :=
  (U.hilbertSchmidtEnergy_ne_top_iff_summable b).mpr (u b)

theorem hs_of_basis (b : HilbertBasis ι ℂ E) (h : Summable fun i => ‖U (b i)‖ ^ 2) :
    HS U := by
  intro κ c
  rw [← U.hilbertSchmidtEnergy_ne_top_iff_summable c,
    U.hilbertSchmidtEnergy_indep c b, U.hilbertSchmidtEnergy_ne_top_iff_summable b]
  exact h

theorem hs_left (A : F →L[ℂ] G) (u : HS U) : HS (A.comp U) := by
  intro ι b
  apply ((A.comp U).hilbertSchmidtEnergy_ne_top_iff_summable b).mp
  exact ne_top_of_le_ne_top (ENNReal.mul_ne_top (ENNReal.pow_ne_top (eNorm_ne_top (x := A)))
    (hs_energy u b)) (A.hilbertSchmidtEnergy_comp_le_left U b)

theorem hs_entries (u : HS U) (b : HilbertBasis ι ℂ E) (c : HilbertBasis κ ℂ F) :
    Summable fun p : ι × κ => ‖⟪c p.2, U (b p.1)⟫_ℂ‖ ^ 2 := by
  refine (summable_prod_of_nonneg (fun _ => sq_nonneg _)).mpr ⟨fun i =>
    c.summable_norm_sq_inner (U (b i)), ?_⟩
  simpa only [c.tsum_norm_sq_inner] using u b

omit [InnerProductSpace ℂ E] [InnerProductSpace ℂ F] in
theorem hs_norm_mul {x : ι → E} {y : ι → F} (hx : Summable fun i => ‖x i‖ ^ 2)
    (hy : Summable fun i => ‖y i‖ ^ 2) : Summable fun i => ‖x i‖ * ‖y i‖ := by
  refine (hx.add hy).of_nonneg_of_le (fun i => mul_nonneg (norm_nonneg _) (norm_nonneg _))
    (fun i => ?_)
  nlinarith [sq_nonneg (‖x i‖ - ‖y i‖)]

variable [CompleteSpace E]

theorem hs_right (A : G →L[ℂ] E) (u : HS U) : HS (U.comp A) := by
  obtain ⟨_, c, _⟩ := exists_hilbertBasis ℂ E
  intro ι b
  apply ((U.comp A).hilbertSchmidtEnergy_ne_top_iff_summable b).mp
  exact ne_top_of_le_ne_top (ENNReal.mul_ne_top (hs_energy u c)
    (ENNReal.pow_ne_top (eNorm_ne_top (x := A)))) (U.hilbertSchmidtEnergy_comp_le_right A b c)

variable [CompleteSpace F]

theorem hs_adjoint (u : HS U) : HS U.adjoint := by
  obtain ⟨_, b, _⟩ := exists_hilbertBasis ℂ E
  intro κ c
  rw [← U.adjoint.hilbertSchmidtEnergy_ne_top_iff_summable c,
    U.hilbertSchmidtEnergy_adjoint b c]
  exact hs_energy u b

theorem hs_expansion (u : HS U) (v : HS V) (b : HilbertBasis ι ℂ E) :
    Summable (fun i => ‖U (b i)‖ * ‖V.adjoint (b i)‖) ∧
    HasSum (fun i => rankOne ℂ (U (b i)) (V.adjoint (b i))) (U.comp V) := by
  have h := hs_norm_mul (u b) (hs_adjoint v b)
  refine ⟨h, ?_⟩
  have t : Summable (fun i => rankOne ℂ (U (b i)) (V.adjoint (b i))) := by
    apply Summable.of_norm
    simpa only [norm_rankOne] using h
  convert t.hasSum using 1
  ext x
  have a := U.hasSum (b.hasSum_repr (V x))
  have d := (ContinuousLinearMap.apply ℂ F x).hasSum t.hasSum
  change HasSum (fun i => rankOne ℂ (U (b i)) (V.adjoint (b i)) x) _ at d
  simp only [rankOne_apply, ContinuousLinearMap.adjoint_inner_left] at d
  simp only [map_smul, b.repr_apply_apply] at a
  exact a.unique d

theorem hs_columns_le {W : E →L[ℂ] F} (u : HS U) (w : HS W) (b : HilbertBasis ι ℂ E) :
    ∑' i, ‖U (b i)‖ * ‖W (b i)‖ ≤ U.hilbertSchmidtNorm * W.hilbertSchmidtNorm := by
  obtain ⟨x, hx, _⟩ := b.existsUnique_columnOperator_eq (hs_energy u b)
  obtain ⟨y, hy, _⟩ := b.existsUnique_columnOperator_eq (hs_energy w b)
  rw [← hx, ← hy]
  simpa [lp.norm_toNorm] using lp.tsum_mul_le_mul_norm' (p := 2) (q := 2)
    (by simpa using Real.HolderConjugate.two_two) (lp.toNorm x) (lp.toNorm y)

theorem hs_nuclear_le (u : HS U) (v : HS V) :
    (U.comp V).nuclearENorm ≤ ENNReal.ofReal (U.hilbertSchmidtNorm * V.hilbertSchmidtNorm) := by
  obtain ⟨_, b, _⟩ := exists_hilbertBasis ℂ E
  obtain ⟨s, h⟩ := hs_expansion u v b
  refine (ContinuousLinearMap.nuclearENorm_le_tsum_of_hasSum h).trans ?_
  have e (i) : (rankOne ℂ (U (b i)) (V.adjoint (b i))).nuclearENorm =
      ENNReal.ofReal (‖U (b i)‖ * ‖V.adjoint (b i)‖) := by
    rw [rankOne_def, ContinuousLinearMap.nuclearENorm_smulRight, ← ofReal_norm,
      innerSL_apply_norm, ← ofReal_norm, ENNReal.ofReal_mul (norm_nonneg _), mul_comm]
  simp_rw [e]
  rw [← ENNReal.ofReal_tsum_of_nonneg (fun _ => by positivity) s]
  apply ENNReal.ofReal_le_ofReal
  simpa only [V.hilbertSchmidtNorm_adjoint] using hs_columns_le u (hs_adjoint v) b

theorem hs_product (u : HS U) (v : HS V) : Summable (U.comp V).singularValue :=
  (U.comp V).nuclearENorm_ne_top_iff_summable.mp
    (ne_top_of_le_ne_top ENNReal.ofReal_ne_top (hs_nuclear_le u v))

theorem hs_bound (u : HS U) (v : HS V) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ D : E →L[ℂ] E, ((U.comp D).comp V).nuclearENorm.toReal ≤ C * ‖D‖ := by
  obtain ⟨_, b, _⟩ := exists_hilbertBasis ℂ E
  refine ⟨U.hilbertSchmidtNorm * V.hilbertSchmidtNorm,
    mul_nonneg U.hilbertSchmidtNorm_nonneg V.hilbertSchmidtNorm_nonneg, fun D => ?_⟩
  have m : (U.comp D).hilbertSchmidtNorm ≤ U.hilbertSchmidtNorm * ‖D‖ := by
    apply le_of_sq_le_sq _ (mul_nonneg U.hilbertSchmidtNorm_nonneg (norm_nonneg D))
    rw [mul_pow, U.sq_hilbertSchmidtNorm b, (U.comp D).sq_hilbertSchmidtNorm b,
      ← toReal_eNorm D, ← ENNReal.toReal_pow, ← ENNReal.toReal_mul]
    exact ENNReal.toReal_mono
      (ENNReal.mul_ne_top (hs_energy u b) (ENNReal.pow_ne_top eNorm_ne_top))
      (U.hilbertSchmidtEnergy_comp_le_right D b b)
  refine (ENNReal.toReal_mono ENNReal.ofReal_ne_top (hs_nuclear_le (hs_right D u) v)).trans ?_
  rw [ENNReal.toReal_ofReal (mul_nonneg (U.comp D).hilbertSchmidtNorm_nonneg
    V.hilbertSchmidtNorm_nonneg), mul_right_comm _ V.hilbertSchmidtNorm]
  exact mul_le_mul_of_nonneg_right m V.hilbertSchmidtNorm_nonneg

theorem hs_cycle_basis (u : HS U) (v : HS V)
    (b : HilbertBasis ι ℂ E) (c : HilbertBasis κ ℂ F) :
    HasSum (fun j => ⟪c j, U (V (c j))⟫_ℂ) (∑' i, ⟪b i, V (U (b i))⟫_ℂ) := by
  let f (i : ι) (j : κ) := ⟪c j, U (b i)⟫_ℂ * ⟪b i, V (c j)⟫_ℂ
  have s : Summable (Function.uncurry f) := by
    apply Summable.of_norm
    have d : Summable fun p : ι × κ => ‖⟪b p.1, V (c p.2)⟫_ℂ‖ ^ 2 :=
      (hs_entries v c b).prod_symm
    simpa only [Function.uncurry, f, norm_mul] using hs_norm_mul (hs_entries u b c) d
  have l (j : κ) : ∑' i, f i j = ⟪c j, U (V (c j))⟫_ℂ := by
    simpa only [ContinuousLinearMap.adjoint_inner_left, f] using
      b.tsum_inner_mul_inner (U.adjoint (c j)) (V (c j))
  have r (i : ι) : ∑' j, f i j = ⟪b i, V (U (b i))⟫_ℂ := by
    simpa only [ContinuousLinearMap.adjoint_inner_left, f, mul_comm] using
      c.tsum_inner_mul_inner (V.adjoint (b i)) (U (b i))
  have t : Summable (fun j => ∑' i, f i j) := s.prod_symm.prod
  have h : HasSum (fun j => ∑' i, f i j) (∑' i, ∑' j, f i j) := by
    rw [← s.tsum_comm]
    exact t.hasSum
  simpa only [l, r] using h

theorem hs_trace (u : HS U) (v : HS V) :
    Schatten.HasTrace (U.comp V) (Schatten.trace (V.comp U)) :=
  ⟨hs_product u v, fun c => hs_cycle_basis u v (exists_hilbertBasis ℂ E).choose_spec.choose c⟩

theorem hs_cycle (u : HS U) (v : HS V) :
    Schatten.trace (U.comp V) = Schatten.trace (V.comp U) :=
  (hs_trace u v).value

end Toda.Fred
