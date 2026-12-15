module

public import TodaDet.Intrinsic
public import TodaSector.RectIntegral

/-! The Schmidt expansion controls the total mass of an atomic representation.
This gives a common determinant and trace in every Hilbert basis. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology MeasureTheory InnerProductSpace
open scoped _root_.Classical
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    {ι : Type} {u v : ι → E} {A : E →L[ℂ] E}

theorem controlled_expansion (h : Summable A.singularValue) :
    ∃ (ι : Type) (u v : ι → E), Countable ι ∧ Nonempty ι ∧
      Summable (fun i => ‖u i‖ * ‖v i‖) ∧ HasSum (fun i => rankOne ℂ (u i) (v i)) A ∧
      (∑' i, ‖u i‖ * ‖v i‖) ≤ A.nuclearENorm.toReal := by
  have ha := A.nuclearENorm_ne_top_iff_summable.mpr h
  obtain ⟨κ,e,f,σ,ct,p,q,r,_,s,_⟩ :=
    (ContinuousLinearMap.isCompactOperator_of_nuclearENorm_ne_top ha).exists_orthonormal_hasSum_rankOne
  cases isEmpty_or_nonempty κ with
  | inl he =>
    have z : A = 0 := s.unique (hasSum_zero.congr_fun fun i => isEmptyElim i)
    refine ⟨Unit,fun _ => 0,fun _ => 0,inferInstance,inferInstance,?_,?_,?_⟩ <;>
      simp [z]
  | inr ne =>
    have b (t : Finset κ) : ∑ i ∈ t, σ i ≤ A.nuclearENorm.toReal := by
      have g := (A.norm_sum_inner_le_kyFanGauge
        (q.comp (fun i : t => i.val) Subtype.val_injective)
        (p.comp (fun i : t => i.val) Subtype.val_injective)).trans
          (show (A.kyFanGauge (Fintype.card t) : ℝ) ≤ A.nuclearENorm.toReal from
            by simpa using ENNReal.toReal_mono ha (A.kyFanGauge_le_nuclearENorm (Fintype.card t)))
      have d (i : κ) : inner ℂ (f i) (f i) = 1 := by simp [q.norm_eq_one]
      have m (i : κ) : inner ℂ (f i) (A (e i)) = (σ i : ℂ) := by
        rw [Schatten.schmidt_apply p s,inner_smul_right,d,mul_one]
        rfl
      simp only [Function.comp_apply,m] at g
      have a : ‖((∑ i ∈ t, σ i : ℝ) : ℂ)‖ ≤ A.nuclearENorm.toReal := by
        rw [← t.sum_coe_sort σ,Complex.ofReal_sum]
        exact g
      rw [Complex.norm_real] at a
      exact (le_abs_self _).trans a
    have sm := summable_of_sum_le (fun i => (r i).le) b
    let x := fun i => (σ i : ℂ) • f i
    have z : (fun i => ‖x i‖ * ‖e i‖) = σ := by
      funext i
      simp only [x,norm_smul,p.norm_eq_one,q.norm_eq_one,mul_one,Complex.norm_real,
        Real.norm_of_nonneg (r i).le]
    refine ⟨κ,x,e,ct,ne,by rw [z]; exact sm,?_,by rw [z]; exact sm.tsum_le_of_sum_le b⟩
    apply s.congr_fun
    intro i
    ext1 y
    simp only [rankOne_apply,smul_apply,x]
    exact smul_comm _ _ _

theorem expansion (h : Summable A.singularValue) :
    ∃ (ι : Type) (u v : ι → E), Countable ι ∧ Summable (fun i => ‖u i‖ * ‖v i‖) ∧
      HasSum (fun i => rankOne ℂ (u i) (v i)) A := by
  obtain ⟨κ,x,y,c,_,s,t,_⟩ := controlled_expansion h
  exact ⟨κ,x,y,c,s,t⟩

variable [SecondCountableTopology E]

theorem trace_bound (h : Summable A.singularValue) :
    ‖Schatten.trace A‖ ≤ A.nuclearENorm.toReal := by
  obtain ⟨κ,e,_⟩ := exists_hilbertBasis ℂ E
  have p := Schatten.trace_of_summable h
  have g : Tendsto (fun s : Finset κ => ∑ i ∈ s, inner ℂ (e i) (A (e i))) atTop
      (𝓝 (Schatten.trace A)) := p.basis e
  exact le_of_tendsto g.norm
    (Eventually.of_forall (Sector.diagonal_cap p e))

theorem trace_expansion (h : Summable A.singularValue)
    (s : Summable (fun i => ‖u i‖ * ‖v i‖))
    (t : HasSum (fun i => rankOne ℂ (u i) (v i)) A) :
    Schatten.trace A = ∑' i, inner ℂ (v i) (u i) := by
  have p : Schatten.HasTrace A (∑' i, inner ℂ (v i) (u i)) := by
    refine (Schatten.trace_iff (ContinuousLinearEquiv.refl ℂ E) (B := A)).mpr
      ⟨Schatten.singular_iff.mpr h,?_⟩
    refine Schatten.series_limit (x := u) (v := fun i => innerSL ℂ (v i)) t ?_
    simpa only [innerSL_apply_norm,mul_comm] using s
  exact p.value

theorem atomic_det [Countable ι] [Nonempty ι] [MeasurableSpace ι] [MeasurableSingletonClass ι]
    [TopologicalSpace ι] [DiscreteTopology ι] {μ : Measure ι} [IsFiniteMeasure μ]
    (s : Summable (fun i => ‖u i‖ * ‖v i‖))
    (t : HasSum (fun i => rankOne ℂ (u i) (v i)) A)
    (int : ∀ f : ι → ℂ, (∃ C : ℝ, ∀ i, ‖f i‖ ≤ C) →
      HasSum (fun i => (↑(‖u i‖ * ‖v i‖) : ℂ) * f i) (∫ i, f i ∂μ)) :
    Det.detOneAdd A =
      Fredholm.det μ (fun i j => inner ℂ (Det.direction (v i)) (Det.direction (u j))) := by
  refine Det.NuclearLimit.det ⟨ι,u,v,inferInstance,s,t,?_⟩
  have b (i j) : ‖inner ℂ (Det.direction (v i)) (Det.direction (u j))‖ ≤ 1 :=
    Det.small _ _ (Det.direction_bound _) (Det.direction_bound _)
  exact (SplitDet.sections int b).congr' (Eventually.of_forall fun r => (Det.gram u v r).symm)

theorem section_limit (h : Summable A.singularValue) (e : HilbertBasis ι ℂ E) :
    Tendsto (Det.sectionDet A e) atTop (𝓝 (Det.detOneAdd A)) := by
  obtain ⟨κ,x,y,ct,ne,s,t,_⟩ := controlled_expansion h
  let _ : TopologicalSpace κ := ⊥
  have : DiscreteTopology κ := ⟨rfl⟩
  let _ : MeasurableSpace κ := borel κ
  have : BorelSpace κ := ⟨rfl⟩
  obtain ⟨μ,fin,int⟩ := NuclearDet.atomic (fun i => mul_nonneg (norm_nonneg (x i))
    (norm_nonneg (y i))) s
  have b (i j) : ‖inner ℂ (Det.direction (y i)) (Det.direction (x j))‖ ≤ 1 :=
    Det.small _ _ (Det.direction_bound _) (Det.direction_bound _)
  exact Det.NuclearLimit.basis (d := Fredholm.det μ
    (fun i j => inner ℂ (Det.direction (y i)) (Det.direction (x j))))
    ⟨κ,x,y,ct,s,t,(SplitDet.sections int b).congr' (Eventually.of_forall fun r =>
      (Det.gram x y r).symm)⟩ e

end Toda.Fred
