module

public import TodaDet.ProfileNuclearAction

/-! An absolutely summable family of rank one operators for the Fredholm integral operator. -/
@[expose] public section
noncomputable section
namespace Toda.NuclearDet
open Filter Topology MeasureTheory Complex
open scoped ComplexConjugate
variable {α ι : Type*} {p q : ι → α → ℂ} {K : α → α → ℂ} {B : ℝ}

variable [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
  {μ : Measure α} [IsFiniteMeasure μ]

theorem expansion (μ : Measure α) [IsFiniteMeasure μ] {K : α → α → ℂ}
    (h : Minor.Good K) {ι : Type*} [Countable ι] (p q : ι → α → ℂ) {B : ℝ}
    (cp : ∀ i, Continuous (p i)) (cq : ∀ i, Continuous (q i))
    (bp : ∀ x, Summable (fun i => ‖p i x‖^2) ∧ ∑' i, ‖p i x‖^2 ≤ B)
    (bq : ∀ x, Summable (fun i => ‖q i x‖^2) ∧ ∑' i, ‖q i x‖^2 ≤ B)
    (expan : ∀ x y, HasSum (fun i => p i x * q i y) (K x y)) :
    ∃ u v : ι → Lp ℂ 2 μ, (∀ i, u i =ᵐ[μ] p i) ∧
      (∀ i, v i =ᵐ[μ] (fun x => conj (q i x))) ∧ Summable (fun i => ‖u i‖ * ‖v i‖) ∧
      (∀ i j, inner ℂ (v i) (u j) = ∫ t, q i t * p j t ∂μ) ∧
      ∀ f : Lp ℂ 2 μ, HasSum (fun i => inner ℂ (v i) f • u i) (Minor.operator μ h f) := by
  obtain ⟨u,hu,su⟩ := lift μ cp bp
  have c (i) : Continuous (fun x => conj (q i x)) := continuous_conj.comp (cq i)
  obtain ⟨v,hv,sv⟩ := lift μ (B := B) c (fun x => by simpa using bq x)
  have sm : Summable (fun i => ‖u i‖ * ‖v i‖) :=
    Summable.of_nonneg_of_le (fun _ => by positivity) (fun i => productBound _ _) (su.add sv)
  refine ⟨u,v,hu,hv,sm,fun i j => pair hv i _ (hu j),?_⟩
  intro f
  let g := fun i => inner ℂ (v i) f • u i
  have sg : Summable (fun i => ‖g i‖) := by
    refine Summable.of_nonneg_of_le (fun _ => norm_nonneg _) ?_ (sm.mul_right ‖f‖)
    intro i
    unfold g
    rw [norm_smul]
    calc
      _ ≤ ‖v i‖ * ‖f‖ * ‖u i‖ :=
        mul_le_mul_of_nonneg_right (norm_inner_le_norm _ _) (norm_nonneg _)
      _ = _ := by ring
  have eq : (∑' i, g i) = Minor.operator μ h f := by
    apply Lp.ext
    have e : ∀ᵐ x ∂μ, ∀ i, g i x = inner ℂ (v i) f * p i x := by
      refine ae_all_iff.mpr fun i => ?_
      filter_upwards [Lp.coeFn_smul (inner ℂ (v i) f) (u i),hu i] with x a b
      exact a.trans (congrArg (inner ℂ (v i) f * ·) b)
    filter_upwards [Lp.hasSum_coeFn_tsum (tsum_eNorm_ne_top_iff_summable_norm.mpr sg),
      Minor.representation h f,e] with x hx ex gx
    rw [ex]
    simp_rw [gx] at hx
    exact hx.unique (act bp bq expan hv f x)
  rw [← eq]
  exact sg.of_norm.hasSum

end Toda.NuclearDet
