import SemigroupVacuum
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {U : ℝ → H →L[ℂ] H} {ρ : ℝ}

theorem small_orbit {r : ℝ} (hr : 0 < r) {n : ℕ} (he : r^(n+1) = ρ) (k : ℕ) :
    r^k = Real.exp ((k * dt n) * Real.log ρ) := by
  rw [← he,Real.log_pow,Nat.cast_succ]
  have h : 0 < (n:ℝ)+1 := by positivity
  rw [show (k * dt n) * (((n:ℝ)+1) * Real.log r) = (k:ℝ) * Real.log r by
        unfold dt
        field_simp,← Real.log_pow,Real.exp_log (pow_pos hr _)]

theorem compact_vectors (T : H →L[ℂ] H) (hc : IsCompactOperator T) (hρ : 0 < ρ)
    (x : ℕ → H) (hn : ∀ n, ‖x n‖ = 1) (he : ∀ n, T (x n) = (ρ:ℂ) • x n) :
    ∃ v : H, ‖v‖ = 1 ∧ ∃ f : ℕ → ℕ, StrictMono f ∧ Tendsto (x ∘ f) atTop (𝓝 v) := by
  obtain ⟨K,hK,hsub⟩ := hc.image_closedBall_subset_compact (f := T.toLinearMap) 1
  have hm (n : ℕ) : T (x n) ∈ K := hsub ⟨x n,by simp [Metric.mem_closedBall,hn],rfl⟩
  obtain ⟨y,_,f,hf,hl⟩ := hK.tendsto_subseq (x := fun n => T (x n)) hm
  have hh : Tendsto (x ∘ f) atTop (𝓝 ((ρ:ℂ)⁻¹ • y)) := by
    refine (hl.const_smul (ρ:ℂ)⁻¹).congr' (Eventually.of_forall fun i => ?_)
    simp only [Function.comp_apply,he,inv_smul_smul₀ (Complex.ofReal_ne_zero.mpr hρ.ne')]
  refine ⟨_,tendsto_nhds_unique hh.norm ?_,f,hf,hh⟩
  exact tendsto_const_nhds.congr' (Eventually.of_forall fun i => (hn (f i)).symm)

theorem mesh_approx (t : ℝ) (ht : 0 ≤ t) :
    Tendsto (fun n : ℕ => (⌊t*((n:ℝ)+1)⌋₊ : ℝ) * dt n) atTop (𝓝 t) := by
  have h : Tendsto (fun n : ℕ => (n:ℝ)+1) atTop atTop :=
    tendsto_atTop_add_const_right atTop (1:ℝ) tendsto_natCast_atTop_atTop
  simpa only [Function.comp_def,dt,← mul_div_assoc,mul_one] using
    (tendsto_nat_floor_mul_div_atTop ht).comp h

variable [CompleteSpace H]

theorem common_vacuum (h : Evolution U) (hc : IsCompactOperator (U 1))
    (hρ : Leading (U 1) ρ) (hs : ∀ n, ∃ r, Leading (U (dt n)) r) :
    ∃ v : H, ‖v‖ = 1 ∧ ∀ t : ℝ, 0 ≤ t →
      U t v = (Real.exp (t * Real.log ρ) : ℂ) • v := by
  choose r hr using hs
  choose x hx he using fun n => unit_vector (hr n)
  have hp (n : ℕ) := same_radius h hρ (hr n)
  have hh (n : ℕ) : U 1 (x n) = (ρ:ℂ) • x n := by rw [time_one h n,he,hp]
  obtain ⟨v,hv,f,hf,hl⟩ := compact_vectors _ hc hρ.1 x hx hh
  refine ⟨v,hv,fun t ht => ?_⟩
  let k := fun i => ⌊t*((f i:ℝ)+1)⌋₊
  let a := fun i => (k i:ℝ) * dt (f i)
  have ha : Tendsto a atTop (𝓝 t) := (mesh_approx t ht).comp hf.tendsto_atTop
  have ht' := h.joint a (x ∘ f) t v (fun i => mul_nonneg (Nat.cast_nonneg _) (dt_pos _).le) ha hl
  have hc' : Continuous (fun u => (Real.exp (u * Real.log ρ) : ℂ)) := by fun_prop
  refine tendsto_nhds_unique_of_eventuallyEq ht'
    ((hc'.continuousAt.tendsto.comp ha).smul hl) (Eventually.of_forall fun i => ?_)
  change U (k i * dt (f i)) (x (f i)) =
    (Real.exp (k i * dt (f i) * Real.log ρ) : ℂ) • x (f i)
  rw [iterate_time h,he,small_orbit (hr (f i)).1 (hp (f i))]

end Toda.Transfer
