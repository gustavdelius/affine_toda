import GridEvolution
import NormVacuum
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {A : ℕ → H →L[ℂ] H} {q : ℕ → ℕ} {U : ℝ → H →L[ℂ] H}

theorem moving_eigenvectors {B : ℕ → H →L[ℂ] H} {T : H →L[ℂ] H}
    (hl : Tendsto B atTop (𝓝 T)) (hc : IsCompactOperator T)
    (x : ℕ → H) (hx : ∀ i, ‖x i‖ = 1) {r : ℕ → ℝ} {ρ : ℝ}
    (hp : 0 < ρ) (hr : Tendsto r atTop (𝓝 ρ))
    (he : ∀ i, B i (x i) = (r i:ℂ) • x i) :
    ∃ v : H, ‖v‖ = 1 ∧ ∃ f : ℕ → ℕ, StrictMono f ∧ Tendsto (x ∘ f) atTop (𝓝 v) := by
  obtain ⟨K,hK,hsub⟩ := hc.image_closedBall_subset_compact (f := T.toLinearMap) 1
  have hm (n : ℕ) : T (x n) ∈ K := hsub ⟨x n,by simp [Metric.mem_closedBall,hx],rfl⟩
  obtain ⟨y,_,f,hf,hy⟩ := hK.tendsto_subseq (x := fun n => T (x n)) hm
  have hh : Tendsto (fun i => B (f i) (x (f i))) atTop (𝓝 y) := by
    apply hy.congr_dist
    have hd := (tendsto_const_nhds (x := T)).sub (hl.comp hf.tendsto_atTop)
    rw [sub_self] at hd
    apply squeeze_zero (fun _ => dist_nonneg) _ (tendsto_zero_iff_norm_tendsto_zero.mp hd)
    intro i
    rw [dist_eq_norm]
    simpa only [Function.comp_apply,sub_apply,hx,mul_one] using (T - B (f i)).le_opNorm (x (f i))
  have hi := (Complex.continuous_ofReal.continuousAt.tendsto.comp
    (hr.comp hf.tendsto_atTop)).inv₀ (Complex.ofReal_ne_zero.mpr hp.ne')
  have hv : Tendsto (x ∘ f) atTop (𝓝 ((ρ:ℂ)⁻¹ • y)) := by
    apply (hi.smul hh).congr'
    filter_upwards [(hr.comp hf.tendsto_atTop).eventually (lt_mem_nhds hp)] with i h
    simp only [Function.comp_apply,he]
    exact inv_smul_smul₀ (Complex.ofReal_ne_zero.mpr (show 0 < r (f i) from h).ne') _
  refine ⟨_,tendsto_nhds_unique hv.norm ?_,f,hf,hv⟩
  exact tendsto_const_nhds.congr' (Eventually.of_forall fun i => (hx (f i)).symm)

theorem GridLimit.orbit (h : GridLimit A q U) {d : ℕ → ℝ} (hd : ∀ i, Leading (A i) (d i))
    (hl : Tendsto (fun i => A i ^ (q i+1)) atTop (𝓝 (U 1)))
    (hc : IsCompactOperator (U 1)) {ρ : ℝ} (hp : 0 < ρ)
    (hr : Tendsto (fun i => d i ^ (q i+1)) atTop (𝓝 ρ)) :
    ∃ v : H, ‖v‖ = 1 ∧ ∀ t : ℝ, 0 ≤ t →
      U t v = (Real.exp (t * Real.log ρ) : ℂ) • v := by
  choose x hx he using fun i => unit_vector (hd i)
  obtain ⟨v,hv,f,hf,hs⟩ := moving_eigenvectors hl hc x hx hp hr (fun i => he i _)
  refine ⟨v,hv,fun t ht => ?_⟩
  let k := ticks q t ∘ f
  have ha : Tendsto (fun n => (k n:ℝ) * dt (q (f n))) atTop (𝓝 t) :=
    (h.round ht).comp hf.tendsto_atTop
  have hu := h.strong f k _ _ _ hf.tendsto_atTop ha hs
  have hh := Complex.continuous_ofReal.continuousAt.tendsto.comp
    (Real.continuous_exp.continuousAt.tendsto.comp (ha.mul ((hr.comp hf.tendsto_atTop).log hp.ne')))
  refine tendsto_nhds_unique_of_eventuallyEq hu (hh.smul hs) (Eventually.of_forall fun n => ?_)
  change (A (f n) ^ k n) (x (f n)) = (Real.exp (k n * dt (q (f n)) * Real.log (d (f n) ^ (q (f n)+1))) : ℂ) • x (f n)
  rw [he,small_orbit (hd (f n)).1 (n := q (f n)) rfl (k n)]

end Toda.Transfer
