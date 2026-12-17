import RadiusOrder
import PositiveTrace
open Filter Topology ContinuousLinearMap MeasureTheory
open scoped ENNReal InnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer.Pair
variable {H X : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]
    {F G : Pair μ H} {r : ℝ}

theorem modulus_bound (hf : F.positive)
    (hl : ∀ p q, ‖inner ℂ (G.v p) (G.u q)‖ ≤ F.k p q)
    {z : ℂ} {x : H} (hx : G.op x = z • x) (p : X) :
    ‖z‖ * ‖inner ℂ (G.v p) x‖ ≤ (inner ℂ (F.v p) ((mixed F G).major x)).re := by
  have hi : Integrable (fun q => ‖inner ℂ (G.v q) x‖ * F.k p q) μ := by
    have ht := ((innerSL ℂ (F.v p)).integrable_comp ((mixed F G).int_major x)).norm
    simpa only [innerSL_apply_apply,inner_smul_right,mixed,norm_mul,Complex.norm_real,
      Real.norm_eq_abs,abs_of_nonneg (norm_nonneg _),k_norm hf] using ht
  rw [← norm_mul,← inner_smul_right,← hx,matrix_element,mixed_coord F]
  refine (norm_integral_le_integral_norm _).trans ?_
  apply integral_mono (G.int_scalar x (G.v p)).norm hi
  intro q
  dsimp
  rw [norm_mul]
  exact mul_le_mul_of_nonneg_left (hl _ _) (norm_nonneg _)

theorem modulus_radius (hf : F.positive)
    (hl : ∀ p q, ‖inner ℂ (G.v p) (G.u q)‖ ≤ F.k p q)
    (hr : 0 ≤ r) (hs : spectralRadius ℂ F.op = ENNReal.ofReal r)
    {z : ℂ} (he : Module.End.HasEigenvalue G.op.toLinearMap z) : ‖z‖ ≤ r := by
  by_contra! hn
  obtain ⟨x,hx⟩ := he.exists_hasEigenvector
  have h : G.op x = z • x := hx.apply_eq_smul
  have hz : z ≠ 0 := by intro h0; simp [h0] at hn; exact hr.not_gt hn
  have hne : ∃ p, inner ℂ (G.v p) x ≠ 0 := by
    by_contra! hh
    have hm : G.op x = 0 := by simp [apply_op,hh]
    exact smul_ne_zero hz hx.2 (h.symm.trans hm)
  obtain ⟨p,hp⟩ := hne
  let y := (mixed F G).major x
  let d := ‖z‖
  have hd : 0 < d := hr.trans_lt hn
  have hb (n : ℕ) (t : X) :
      d^n * (d * ‖inner ℂ (G.v t) x‖) ≤ (inner ℂ (F.v t) ((F.op^n) y)).re := by
    induction n generalizing t with
    | zero =>
      rw [pow_zero,pow_zero,one_mul]
      exact modulus_bound hf hl h t
    | succ n ih =>
      rw [pow_succ',pow_succ',mul_apply_eq_comp,coord hf,mul_assoc]
      have h₁ := mul_le_mul_of_nonneg_left (modulus_bound hf hl h t)
        (pow_nonneg hd.le n)
      have h₂ := mul_le_mul_of_nonneg_left h₁ hd.le
      refine h₂.trans ?_
      rw [mixed_coord F,← integral_const_mul,← integral_const_mul]
      have ht := ((innerSL ℂ (F.v t)).integrable_comp ((mixed F G).int_major x)).norm
      have hi : Integrable (fun q => ‖inner ℂ (G.v q) x‖ * F.k t q) μ := by
        simpa only [innerSL_apply_apply,inner_smul_right,mixed,norm_mul,Complex.norm_real,
          Real.norm_eq_abs,abs_of_nonneg (norm_nonneg _),k_norm hf] using ht
      apply integral_mono ((hi.const_mul _).const_mul _) (int_coord hf _ _)
      intro q
      dsimp
      rw [← mul_assoc (d^n),← mul_assoc d, mul_left_comm d (d^n)]
      exact mul_le_mul_of_nonneg_right (ih _) (hf _ _).2.le
  apply growth_obstruction hs hr hn (mul_pos hd (norm_pos_iff.mpr hp)) (‖F.v p‖ * ‖y‖)
  intro n
  exact (hb n p).trans ((le_abs_self _).trans (coordinate_bound _ _ _))

theorem gram_compare (hf : F.positive) (he : ∀ p, G.v p = G.u p)
    (hl : ∀ p q, ‖inner ℂ (G.v p) (G.u q)‖ ≤ F.k p q)
    (hr : 0 ≤ r) (hs : spectralRadius ℂ F.op = ENNReal.ofReal r) :
    ‖G.op‖ ≤ r := by
  by_cases hz : G.op = 0
  · simpa [hz] using hr
  have : Nontrivial H := by
    by_contra! h
    exact hz (Subsingleton.elim _ _)
  obtain ⟨z,hz',hh⟩ := spectrum.exists_nnNorm_eq_spectralRadius G.op
  rw [(gram_adjoint G he).spectralRadius_eq_nnNorm] at hh
  have hn : ‖z‖ = ‖G.op‖ := by simpa using congrArg ENNReal.toReal hh
  rw [← hn]
  have hp := norm_pos_iff.mp (hn.symm ▸ norm_pos_iff.mpr hz : 0 < ‖z‖)
  exact modulus_radius hf hl hr hs ((G.compact.hasEigenvalue_iff_mem_spectrum hp).mpr hz')

end Toda.Transfer.Pair
