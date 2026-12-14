import OuterCircle
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {T : H →L[ℂ] H} {U : ℕ → H →L[ℂ] H} {z : ℂ} {b : ℝ} {r : ℕ → ℝ}

theorem resolvent_limit (ht : Tendsto U atTop (𝓝 T)) {w : ℕ → ℂ}
    (hw : Tendsto w atTop (𝓝 z)) (hz : z ∈ resolventSet ℂ T) :
    Tendsto (fun n => resolvent (U n) (w n)) atTop (𝓝 (resolvent T z)) := by
  have hf : ContinuousAt Ring.inverse (algebraMap ℂ (H →L[ℂ] H) z - T) :=
    NormedRing.inverse_continuousAt hz.unit
  exact hf.tendsto.comp (((continuous_algebraMap ℂ (H →L[ℂ] H)).continuousAt.tendsto.comp hw).sub ht)

omit [CompleteSpace H] in
theorem resolvent_lower {A : H →L[ℂ] H} (ha : z ∈ resolventSet ℂ A)
    (he : Module.End.HasEigenvalue T.toLinearMap z) :
    1 ≤ ‖resolvent A z‖ * ‖T - A‖ := by
  obtain ⟨x,hx⟩ := he.exists_hasEigenvector
  have hh : resolvent A z * (algebraMap ℂ (H →L[ℂ] H) z - A) = 1 :=
    Ring.inverse_mul_cancel _ ha
  simp only [Algebra.algebraMap_eq_smul_one] at hh
  have hf : resolvent A z ((T - A) x) = x := by
    rw [sub_apply,show T x = z • x from hx.apply_eq_smul]
    exact congrArg (fun B : H →L[ℂ] H => B x) hh
  apply le_of_mul_le_mul_right _ (norm_pos_iff.mpr hx.2)
  rw [one_mul,mul_assoc]
  exact (congrArg norm hf.symm).le.trans (((resolvent A z).le_opNorm _).trans
    (mul_le_mul_of_nonneg_left ((T-A).le_opNorm _) (norm_nonneg _)))

theorem compact_control (ht : Tendsto U atTop (𝓝 T)) (hc : IsCompactOperator T)
    (hr : Tendsto r atTop (𝓝 b)) (hb : 0 ≤ b)
    (hs : ∀ i, ∀ w ∈ spectrum ℂ (U i), ‖w‖ ≤ r i)
    (z : ℂ) (hz : z ∈ spectrum ℂ T) : ‖z‖ ≤ b := by
  by_contra! hn
  obtain ⟨d,hd,hl,ho⟩ := outer_circle hc hb hn
  obtain ⟨N,hN⟩ := eventually_atTop.1 (hr.eventually (gt_mem_nhds hl))
  have hm (n : ℕ) := max_resolvent (T := U (n+N)) (z := z) hd
    (fun w hw => (hs _ w hw).trans_lt (hN _ (Nat.le_add_left _ _)))
  choose w hw hh using fun n => (hm n).2
  obtain ⟨y,hy,f,hf,hwf⟩ := (isCompact_sphere z d).tendsto_subseq hw
  have hu := ht.comp ((tendsto_add_atTop_nat N).comp hf.tendsto_atTop)
  have hg := resolvent_limit hu hwf (ho y hy)
  have h := hg.norm.mul ((tendsto_const_nhds (x := T)).sub hu).norm
  rw [sub_self,norm_zero,mul_zero] at h
  have he := (hc.hasEigenvalue_iff_mem_spectrum (norm_pos_iff.mp (hb.trans_lt hn))).mpr hz
  apply (zero_lt_one : (0:ℝ) < 1).not_ge
  refine ge_of_tendsto h (Eventually.of_forall fun n => ?_)
  exact (resolvent_lower (hm (f n)).1 he).trans
    (mul_le_mul_of_nonneg_right (hh (f n)) (norm_nonneg _))

end Toda.Transfer
