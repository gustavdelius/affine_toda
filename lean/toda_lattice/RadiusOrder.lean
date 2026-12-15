import TodaTransfer
open Filter Topology ContinuousLinearMap MeasureTheory
open scoped ENNReal InnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer.Pair
variable {H X : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]
    {F G : Pair μ H} {c r : ℝ}

def mixed (F G : Pair μ H) : Pair μ H :=
  ⟨F.u,G.v,F.um,G.vm,F.ub,G.vb⟩

theorem mixed_coord (F G : Pair μ H) (x : H) (p : X) :
    (inner ℂ (F.v p) ((mixed F G).major x)).re =
      ∫ q, ‖inner ℂ (G.v q) x‖ * F.k p q ∂μ := by
  have hi := (innerSL ℂ (F.v p)).integrable_comp ((mixed F G).int_major x)
  simp only [innerSL_apply_apply,inner_smul_right,mixed] at hi
  rw [major,← integral_inner ((mixed F G).int_major x)]
  simp only [inner_smul_right]
  change RCLike.re (∫ q, (‖inner ℂ (G.v q) x‖:ℂ) * inner ℂ (F.v p) (F.u q) ∂μ) = _
  rw [← integral_re hi]
  apply integral_congr_ae
  exact Eventually.of_forall fun q => by simp [k]

theorem mixed_bound (hf : F.positive) (hg : G.positive) (hc : 0 < c)
    (hl : ∀ p q, c * G.k p q ≤ F.k p q) {z : ℂ} {x : H} (hx : G.op x = z • x)
    (p : X) :
    c * ‖z‖ * ‖inner ℂ (G.v p) x‖ ≤ (inner ℂ (F.v p) ((mixed F G).major x)).re := by
  rw [mul_assoc]
  refine (mul_le_mul_of_nonneg_left (major_eigen hg hx p) hc.le).trans ?_
  rw [major_coord hg,mixed_coord F,← integral_const_mul]
  have hi : Integrable (fun q => ‖inner ℂ (G.v q) x‖ * F.k p q) μ := by
    have ht := ((innerSL ℂ (F.v p)).integrable_comp ((mixed F G).int_major x)).norm
    simpa only [innerSL_apply_apply,inner_smul_right,mixed,norm_mul,Complex.norm_real,
      Real.norm_eq_abs,abs_of_nonneg (norm_nonneg _),k_norm hf] using ht
  apply integral_mono ((G.int_scalar x (G.v p)).norm.const_mul _) hi
  intro q
  dsimp
  rw [norm_mul,k_norm hg,mul_left_comm]
  exact mul_le_mul_of_nonneg_left (hl _ _) (norm_nonneg _)

theorem radius_compare (hf : F.positive) (hg : G.positive) (hc : 0 < c)
    (hl : ∀ p q, c * G.k p q ≤ F.k p q)
    (hr : 0 ≤ r) (hs : spectralRadius ℂ F.op = ENNReal.ofReal r)
    {z : ℂ} (he : Module.End.HasEigenvalue G.op.toLinearMap z) : c * ‖z‖ ≤ r := by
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
  let d := c * ‖z‖
  have hd : 0 < d := hr.trans_lt hn
  have hb (n : ℕ) (t : X) :
      d^n * (d * ‖inner ℂ (G.v t) x‖) ≤ (inner ℂ (F.v t) ((F.op^n) y)).re := by
    induction n generalizing t with
    | zero =>
      rw [pow_zero,pow_zero,one_mul]
      exact mixed_bound hf hg hc hl h t
    | succ n ih =>
      rw [pow_succ',pow_succ',mul_apply_eq_comp,coord hf,mul_assoc]
      have h₁ := mul_le_mul_of_nonneg_left (mixed_bound hf hg hc hl h t)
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

end Toda.Transfer.Pair
