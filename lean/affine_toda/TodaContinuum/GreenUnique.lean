module

public import TodaContinuum.GreenExist

/-! The values of the continuous columns throughout the support interval
are uniquely determined, including when the measure has atoms. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}
variable {C : Type*} [Fintype C] {κ : C → ℂ} {P Q Y Z : C → ℝ → ℂ}

open Set

theorem homogeneous {K : ℝ → ℝ → ℂ} {u : ℝ → ℝ} {d : ℝ → ℂ}
    (s : ∀ᵐ t ∂μ, t ∈ Icc (-A) A)
    (ck : Continuous (Function.uncurry K)) (cu : Continuous u)
    (tri : ∀ t y, u t ≤ u y → K t y = 0)
    (cd : Continuous d)
    (hd : ∀ t ∈ Icc (-A) A, d t + (∫ y, K t y * d y ∂μ) = 0) :
    ∀ t ∈ Icc (-A) A, d t = 0 := by
  intro t ht
  let δ := (μ.real univ + 1)⁻¹
  have p : 0 < δ := inv_pos.mpr (add_pos_of_nonneg_of_pos measureReal_nonneg zero_lt_one)
  have q : δ * μ.real univ < 1 := by
    rw [show δ = (μ.real univ + 1)⁻¹ from rfl, inv_mul_lt_iff₀
      (add_pos_of_nonneg_of_pos measureReal_nonneg zero_lt_one),mul_one]
    exact lt_add_one _
  obtain ⟨g,cg,ng,hg⟩ := damp ck cu tri A p
  obtain ⟨a,ha,hmax⟩ := isCompact_Icc.exists_isMaxOn ⟨t,ht⟩ (cd.div cg ng).norm.continuousOn
  let M := ‖d a / g a‖
  have h : ∀ᵐ y ∂μ, ‖K a y * d y / g a‖ ≤ δ * M := by
    filter_upwards [s] with y hy
    rw [show K a y * d y / g a = (K a y * g y / g a) * (d y / g y) by
      field_simp [ng y, ng a],norm_mul]
    exact mul_le_mul (hg _ ha y hy) (hmax hy) (norm_nonneg _) p.le
  have e : M ≤ δ * μ.real univ * M := by
    calc
      _ = ‖∫ y, K a y * d y / g a ∂μ‖ := by
        rw [integral_div]
        unfold M
        rw [eq_neg_of_add_eq_zero_left (hd a ha),neg_div,norm_neg]
      _ ≤ _ := (norm_integral_le_of_norm_le_const h).trans_eq (mul_right_comm _ _ _)
  have z : M ≤ 0 := le_of_not_gt fun hp => (mul_lt_of_lt_one_left hp q).not_ge e
  have w : ‖d t / g t‖ = 0 := le_antisymm (le_trans (hmax ht) z) (norm_nonneg _)
  exact (div_eq_zero_iff.mp (norm_eq_zero.mp w)).resolve_right (ng t)

theorem unique_tri {K : ℝ → ℝ → ℂ} {u : ℝ → ℝ} {a v w : ℝ → ℂ}
    (s : ∀ᵐ t ∂μ, t ∈ Icc (-A) A)
    (ck : Continuous (Function.uncurry K)) (cu : Continuous u)
    (tri : ∀ t y, u t ≤ u y → K t y = 0)
    (cv : Continuous v) (cw : Continuous w)
    (hv : ∀ t ∈ Icc (-A) A, v t + (∫ y, K t y * v y ∂μ) = a t)
    (hw : ∀ t ∈ Icc (-A) A, w t + (∫ y, K t y * w y ∂μ) = a t) :
    EqOn v w (Icc (-A) A) := by
  have h (t : ℝ) (ht : t ∈ Icc (-A) A) :
      v t - w t + (∫ y, K t y * (v y - w y) ∂μ) = 0 := by
    have i {f : ℝ → ℂ} (c : Continuous f) : Integrable (fun y => K t y * f y) μ := by
      have b : Continuous (fun y => K t y * f y) :=
        (ck.comp (continuous_const.prodMk continuous_id)).mul c
      obtain ⟨B,u⟩ := (isCompact_Icc (a := -A) (b := A)).exists_bound_of_continuousOn b.continuousOn
      exact Integrable.of_bound b.aestronglyMeasurable B (s.mono u)
    simp_rw [mul_sub]
    rw [integral_sub (i cv) (i cw)]
    linear_combination hv t ht - hw t ht
  intro t ht
  exact sub_eq_zero.mp (homogeneous s ck cu tri (cv.sub cw) h t ht)

theorem unique_columns {Y' Z' : C → ℝ → ℂ}
    (s : ∀ᵐ t ∂μ, t ∈ Icc (-A) A)
    (v : Volterra κ P Q μ A Y Z) (w : Volterra κ P Q μ A Y' Z') (b : C) :
    EqOn (Y b) (Y' b) (Icc (-A) A) ∧ EqOn (Z b) (Z' b) (Icc (-A) A) := by
  have c := lower_cont κ P Q v.p v.q
  constructor
  · exact unique_tri s c (u := id) continuous_id (fun _ _ h => triangle _ _ _ h)
      (v.y b) (w.y b) (v.left b) (w.left b)
  · apply unique_tri (K := fun t y => lowerK κ P Q y t)
      (a := fun t => out κ Q b t t) (u := Neg.neg) s (c.comp continuous_swap)
      continuous_neg (fun _ _ h => triangle _ _ _ (neg_le_neg_iff.mp h)) (v.z b) (w.z b)
    · intro t ht
      simp_rw [mul_comm _ (Z b _)]
      exact v.right b t ht
    · intro t ht
      simp_rw [mul_comm _ (Z' b _)]
      exact w.right b t ht

end Toda.Green
