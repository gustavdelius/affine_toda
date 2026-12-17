module

public import TodaContinuum.GreenQuad
public import Mathlib.Topology.MetricSpace.Contracting
public import Mathlib.Topology.Order.ProjIcc

/-! Uniform contraction on continuous functions for a small integral kernel. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}

open Set
open scoped NNReal

theorem small_solve {K : ℝ → ℝ → ℂ} {a : ℝ → ℂ}
    (hA : -A ≤ A) (s : ∀ᵐ t ∂μ, t ∈ Icc (-A) A)
    (ck : Continuous (Function.uncurry K)) (ca : Continuous a)
    {δ : ℝ} (p : 0 ≤ δ) (q : δ * μ.real univ < 1)
    (b : ∀ t ∈ Icc (-A) A, ∀ y ∈ Icc (-A) A, ‖K t y‖ ≤ δ) :
    ∃ u : ℝ → ℂ, Continuous u ∧ ∀ t ∈ Icc (-A) A,
      u t + (∫ y, K t y * u y ∂μ) = a t := by
  let D := Icc (-A) A
  let z : ℝ → D := projIcc (-A) A hA
  have cz : Continuous z := continuous_projIcc
  let d : C(D, ℂ) := ⟨fun t => a t,ca.comp continuous_subtype_val⟩
  let F (u : C(D, ℂ)) (y : ℝ) : C(D, ℂ) :=
    ⟨fun t => K t y * u (z y), (ck.comp (continuous_subtype_val.prodMk continuous_const)).mul
      continuous_const⟩
  have int (u : C(D, ℂ)) : Integrable (F u) μ := by
    have c : Continuous (F u) := ContinuousMap.continuous_of_continuous_uncurry _
      ((ck.comp ((continuous_subtype_val.comp continuous_snd).prodMk continuous_fst)).mul
        (u.continuous.comp (cz.comp continuous_fst)))
    obtain ⟨B,hB⟩ := (isCompact_Icc (a := -A) (b := A)).exists_bound_of_continuousOn c.continuousOn
    exact Integrable.of_bound c.aestronglyMeasurable B (s.mono hB)
  let G (u : C(D, ℂ)) := d - ∫ y, F u y ∂μ
  have contract : ContractingWith ⟨δ * μ.real univ, mul_nonneg p measureReal_nonneg⟩ G := by
    refine ⟨q,LipschitzWith.of_dist_le_mul fun u v => ?_⟩
    rw [dist_eq_norm,dist_eq_norm]
    unfold G
    rw [sub_sub_sub_cancel_left,← integral_sub (int v) (int u)]
    have h : ∀ᵐ y ∂μ, ‖F v y - F u y‖ ≤ δ * ‖u-v‖ := by
      filter_upwards [s] with y hy
      apply (ContinuousMap.norm_le _ (mul_nonneg p (norm_nonneg _))).mpr
      intro t
      change ‖K t y * v (z y) - K t y * u (z y)‖ ≤ _
      rw [← mul_sub,norm_mul,norm_sub_rev]
      exact mul_le_mul (b _ t.property y hy) ((u-v).norm_coe_le_norm _) (norm_nonneg _) p
    exact (norm_integral_le_of_norm_le_const h).trans_eq (mul_right_comm _ _ _)
  let u := ContractingWith.fixedPoint G contract
  have e : d - (∫ y, F u y ∂μ) = u := contract.fixedPoint_isFixedPt
  refine ⟨u ∘ z,u.continuous.comp cz,?_⟩
  intro t ht
  have w := congrArg (fun v : C(D, ℂ) => v ⟨t,ht⟩) (sub_eq_iff_eq_add.mp e).symm
  simp only [ContinuousMap.add_apply,ContinuousMap.integral_apply (int u)] at w
  rw [Function.comp_apply,show z t = ⟨t,ht⟩ from projIcc_of_mem hA ht]
  exact w

end Toda.Green
