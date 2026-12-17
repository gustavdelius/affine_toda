import PairVacuum
open Filter Topology ContinuousLinearMap
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  [Nontrivial H] {U : ℕ → H →L[ℂ] H} {T : H →L[ℂ] H} {r : ℕ → ℝ} {b C : ℝ}

omit [Nontrivial H] in
theorem peripheral_limit (ht : Tendsto U atTop (𝓝 T))
    (hs : ∀ n, (r n : ℂ) ∈ spectrum ℂ (U n)) (hr : Tendsto r atTop (𝓝 b)) :
    (b : ℂ) ∈ spectrum ℂ T := by
  have h : Tendsto (fun n => algebraMap ℂ (H →L[ℂ] H) (r n : ℂ) - U n) atTop
      (𝓝 (algebraMap ℂ (H →L[ℂ] H) (b : ℂ) - T)) := by
    exact ((continuous_algebraMap ℂ (H →L[ℂ] H)).continuousAt.tendsto.comp
      (Complex.continuous_ofReal.continuousAt.tendsto.comp hr)).sub ht
  exact nonunits.isClosed.mem_of_tendsto h (Eventually.of_forall hs)

theorem power_control (ht : Tendsto U atTop (𝓝 T)) (hne : T ≠ 0)
    (hr : Tendsto r atTop (𝓝 b)) (hb : 0 ≤ b)
    (hu : ∀ n k : ℕ, ‖U n ^ k‖ ≤ C * r n ^ k) :
    0 < b ∧ ∀ z ∈ spectrum ℂ T, ‖z‖ ≤ b := by
  have h (k : ℕ) : ‖T ^ k‖ ≤ C * b ^ k :=
    le_of_tendsto_of_tendsto ((ht.pow k).norm) ((hr.pow k).const_mul C)
      (Eventually.of_forall fun n => hu n k)
  have hp : 0 < b := by
    refine lt_of_le_of_ne hb ?_
    intro hh
    have ha := h 1
    rw [← hh,pow_one,pow_one,mul_zero] at ha
    exact (norm_pos_iff.mpr hne).not_ge ha
  refine ⟨hp,fun z hz => ?_⟩
  by_contra! he
  have hl := (tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg hb (norm_nonneg z))
    ((div_lt_one (hp.trans he)).mpr he)).const_mul C
  rw [mul_zero] at hl
  obtain ⟨k,hk⟩ := (hl.eventually (gt_mem_nhds zero_lt_one)).exists
  have ha := (spectrum.norm_le_norm_of_mem (spectrum.pow_mem_pow T k hz)).trans (h k)
  rw [norm_pow] at ha
  change C * (b / ‖z‖) ^ k < 1 at hk
  rw [div_pow,← mul_div_assoc,div_lt_one (pow_pos (hp.trans he) _)] at hk
  exact hk.not_ge ha

/-- A fixed positive physical time step. The uniform bound is on all
powers, independently of the mesh. No spectral convergence is assumed. -/
theorem vacuum_limit (ht : Tendsto U atTop (𝓝 T)) (hne : T ≠ 0)
    (hc : ∀ n, IsCompactOperator (U n))
    (hr : ∀ n, 0 < r n) (hs : ∀ n, (r n : ℂ) ∈ spectrum ℂ (U n))
    (hu : ∀ n k : ℕ, ‖U n ^ k‖ ≤ C * r n ^ k)
    {a : ℝ} (ha : 0 < a) :
    ∃ ρ : ℝ, 0 < ρ ∧ Tendsto r atTop (𝓝 ρ) ∧
      Tendsto (fun n => -Real.log (r n) / a) atTop (𝓝 (-Real.log ρ / a)) ∧
      Module.End.HasEigenvalue T.toLinearMap (ρ:ℂ) ∧
      (∀ z ∈ spectrum ℂ T, ‖z‖ ≤ ρ) ∧
      ∀ z ∈ spectrum ℂ T, z ≠ 0 → -Real.log ρ / a ≤ (-Complex.log z / (a:ℂ)).re := by
  obtain ⟨B,hB⟩ := ht.norm.bddAbove_range
  have hb (n : ℕ) : r n ∈ Set.Icc 0 B := by
    have h := spectrum.norm_le_norm_of_mem (hs n)
    rw [Complex.norm_real,Real.norm_eq_abs,abs_of_pos (hr n)] at h
    exact ⟨(hr n).le,h.trans (hB ⟨n,rfl⟩)⟩
  have step (f : ℕ → ℕ) (hf : Tendsto f atTop atTop) :
      ∃ g : ℕ → ℕ, ∃ x : ℝ, Tendsto (fun i => r (f (g i))) atTop (𝓝 x) ∧
        (x:ℂ) ∈ spectrum ℂ T ∧ 0 < x ∧ ∀ z ∈ spectrum ℂ T, ‖z‖ ≤ x := by
    obtain ⟨x,hx,g,hg,hl⟩ := isCompact_Icc.tendsto_subseq (x := r ∘ f) (fun n => hb (f n))
    have hv := ht.comp (hf.comp hg.tendsto_atTop)
    exact ⟨g,x,hl,peripheral_limit hv (fun i => hs (f (g i))) hl,
      power_control hv hne hl hx.1 (fun i k => hu (f (g i)) k)⟩
  obtain ⟨_,ρ,_,hρ,hpos,hmax⟩ := step id tendsto_id
  have hv : Tendsto r atTop (𝓝 ρ) := by
    refine tendsto_of_subseq_tendsto fun f hf => ?_
    obtain ⟨g,x,hl,hx,hxp,hxm⟩ := step f hf
    have h1 := hmax _ hx
    have h2 := hxm _ hρ
    rw [Complex.norm_real,Real.norm_eq_abs,abs_of_pos hxp] at h1
    rw [Complex.norm_real,Real.norm_eq_abs,abs_of_pos hpos] at h2
    exact ⟨g,(le_antisymm h1 h2) ▸ hl⟩
  have hk := isCompactOperator_of_tendsto ht (Eventually.of_forall hc)
  refine ⟨ρ,hpos,hv,((hv.log hpos.ne').neg.div_const a),
    (hk.hasEigenvalue_iff_mem_spectrum (Complex.ofReal_ne_zero.mpr hpos.ne')).mpr hρ,hmax,?_⟩
  intro z hz hz'
  rw [Complex.div_ofReal_re, Complex.neg_re, Complex.log_re]
  exact div_le_div_of_nonneg_right
    (neg_le_neg (Real.log_le_log (norm_pos_iff.mpr hz') (hmax z hz))) ha.le

end Toda.Transfer
