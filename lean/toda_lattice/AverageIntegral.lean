import OrderedLink

open Real Finset Equiv MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

theorem exp_transfer {A : Type} [Fintype A] [Nonempty A]
    {w : ℝ≥0∞} (g : A → ℝ≥0∞) (f : A → ℝ)
    (hw : w ≤ ENNReal.ofReal (exp (average f))) (hf : ∀ p, ENNReal.ofReal (exp (f p)) ≤ g p) :
    w ≤ (Fintype.card A : ℝ≥0∞)⁻¹ * ∑ p, g p := by
  refine (hw.trans (ENNReal.ofReal_le_ofReal (average_exp f))).trans ?_
  rw [average,ENNReal.ofReal_div_of_pos (by positivity), ENNReal.ofReal_natCast,
    ENNReal.ofReal_sum_of_nonneg (fun _ _ => (exp_pos _).le),ENNReal.div_eq_inv_mul]
  exact mul_le_mul_right (sum_le_sum fun p _ => hf p) _

variable {I : Type} [LinearOrder I] [Fintype I]
    {X : Type} [MeasurableSpace X] [Nonempty X] {μ : Measure X} [IsFiniteMeasure μ]
    {b : X → ℝ≥0∞} {k : X → X → ℝ≥0∞} {γ C : ℝ}

omit [Nonempty X] [IsFiniteMeasure μ] in
theorem order_meas (h : Step μ b k γ C (Fintype.card I)) (p : Perm I) :
    Measurable (fun x : I → X => ∏ i, orderedLink b k x p i ^ γ) := by
  let _ := LinearOrder.lift' p p.injective
  exact chain_meas h univ

theorem average_integral (h : Step μ b k γ C (Fintype.card I))
    (w : (I → X) → ℝ≥0∞)
    (hw : ∀ᵐ x ∂Measure.pi (fun _ : I => μ), ∃ f : Perm I → ℝ,
      w x ≤ ENNReal.ofReal (exp (average f)) ∧
      ∀ p, ENNReal.ofReal (exp (f p)) ≤ ∏ i, orderedLink b k x p i ^ γ) :
    (∫⁻ x, w x ∂Measure.pi (fun _ => μ)) ≤ ENNReal.ofReal C ^ Fintype.card I := by
  let g := fun (p : Perm I) (x : I → X) => ∏ i, orderedLink b k x p i ^ γ
  let n := (Fintype.card (Perm I) : ℝ≥0∞)
  have hn : n ≠ 0 := by unfold n; positivity
  have hf : n ≠ ⊤ := by unfold n; simp
  calc
    _ ≤ ∫⁻ x, n⁻¹ * ∑ p, g p x ∂Measure.pi (fun _ => μ) := by
      apply lintegral_mono_ae
      filter_upwards [hw] with x hx
      obtain ⟨f,hf,hg⟩ := hx
      exact exp_transfer _ f hf hg
    _ ≤ _ := by
      rw [lintegral_const_mul' _ _ (ENNReal.inv_ne_top.mpr hn),
        lintegral_finsetSum univ (fun p _ => order_meas h p)]
      refine (mul_le_mul_right (sum_le_sum (fun p _ => order_integral h p)) _).trans ?_
      rw [sum_const,card_univ,nsmul_eq_mul,← mul_assoc,ENNReal.inv_mul_cancel hn hf,one_mul]

end Toda.NN
