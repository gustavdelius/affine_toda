import LiftZero
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {A : ℕ → H →L[ℂ] H} {q : ℕ → ℕ} {U : ℝ → H →L[ℂ] H}

def PositiveTimes (A : ℕ → H →L[ℂ] H) (q : ℕ → ℕ) (U : ℝ → H →L[ℂ] H) :=
  ∀ (f k : ℕ → ℕ) (t : ℝ), Tendsto f atTop atTop → (∀ j, 0 < k j) → 0 < t →
    Tendsto (fun j => (k j:ℝ) * dt (q (f j))) atTop (𝓝 t) →
    Tendsto (fun j => A (f j)^k j) atTop (𝓝 (U t))

theorem PositiveTimes.grid (h : PositiveTimes A q U) (hq : Tendsto q atTop atTop)
    (hz : FreeZero A q) (h0 : U 0 = 1) : GridLimit A q U := by
  refine ⟨hq,?_⟩
  intro f k x t v hf ht hx
  have hn : 0 ≤ t := ge_of_tendsto ht (Eventually.of_forall fun j =>
    mul_nonneg (Nat.cast_nonneg _) (dt_pos _).le)
  rcases hn.eq_or_lt with he|hp
  · subst t
    rw [h0]
    exact hz f k x v hf ht hx
  have he : ∀ᶠ j in atTop, max (k j) 1 = k j := by
    filter_upwards [ht.eventually (lt_mem_nhds hp)] with j hj
    apply max_eq_left
    by_contra! hh
    have hzero : k j = 0 := by omega
    change 0 < (k j:ℝ) * dt (q (f j)) at hj
    simp [hzero] at hj
  have hl := h f (fun j => max (k j) 1) t hf (fun j => lt_of_lt_of_le Nat.zero_lt_one (le_max_right (k j) 1)) hp
    (ht.congr' (he.mono fun j hj => by simp only [hj]))
  have hc : Continuous (fun p : (H →L[ℂ] H) × H => p.1 p.2) :=
    continuous_fst.clm_apply continuous_snd
  exact (hc.continuousAt.tendsto.comp (hl.prodMk_nhds hx)).congr'
    (he.mono fun j hj => by simp only [Function.comp_apply,hj])

theorem PositiveTimes.one (h : PositiveTimes A q U) :
    Tendsto (fun i => A i ^ (q i+1)) atTop (𝓝 (U 1)) := by
  apply h id (fun i => q i+1) 1 tendsto_id (fun _ => Nat.succ_pos _) zero_lt_one
  apply tendsto_const_nhds.congr'
  exact Eventually.of_forall fun i => by
    simp only [id_eq,Nat.cast_succ,dt,one_div,mul_inv_cancel₀ (by positivity : (q i:ℝ)+1 ≠ 0)]

variable [CompleteSpace H]


theorem GridLimit.relative_vacuum [Nontrivial H] (h : GridLimit A q U)
    (hc : ∀ i, IsCompactOperator (A i))
    {d : ℕ → ℝ} (hd : ∀ i, Leading (A i) (d i)) (hb : ∃ δ : ℝ, 0 < δ ∧ ∀ᶠ i in atTop, δ ≤ d i ^ (q i+1))
    (hl : Tendsto (fun i => A i ^ (q i+1)) atTop (𝓝 (U 1))) :
    ∃ (E₀ : ℝ) (v : H), ‖v‖ = 1 ∧
      Tendsto (fun i => -((q i:ℝ)+1) * Real.log (d i)) atTop (𝓝 E₀) ∧
      (v,(E₀:ℂ) • v) ∈ (hamiltonian U).graph ∧
      ∀ (E : ℂ) (w : H), w ≠ 0 → (w,E • w) ∈ (hamiltonian U).graph → E₀ ≤ E.re := by
  have ht : IsCompactOperator (U 1) := by
    apply isCompactOperator_of_tendsto hl
    refine Eventually.of_forall fun i => ?_
    rw [pow_succ']
    exact (hc i).comp_clm _
  have hp (i : ℕ) := (hd i).power (q i+1)
  obtain ⟨ρ,_,hr,hs,hm⟩ := compact_radius hl ht (r := fun i => d i ^ (q i+1))
    (fun i => (hp i).1) (fun i => leading_mem (hp i)) (fun i => (hp i).2.2)
  obtain ⟨δ,hδ,hb⟩ := hb
  have hρ := hδ.trans_le (ge_of_tendsto hr hb)
  have hh : Leading (U 1) ρ :=
    ⟨hρ,(ht.hasEigenvalue_iff_mem_spectrum (Complex.ofReal_ne_zero.mpr hρ.ne')).mpr hs,hm⟩
  obtain ⟨v,hv,he⟩ := h.orbit hd hl ht hρ hr
  refine ⟨-Real.log ρ,v,hv,?_,(energy_iff _ _ _).mpr ?_,?_⟩
  · exact (hr.log hρ.ne').neg.congr' (Eventually.of_forall fun i => by
      simp only [Real.log_pow,Nat.cast_succ,neg_mul])
  · simpa using vacuum_derivative he
  · intro E w hw hw'
    rw [energy_iff,← neg_smul] at hw'
    exact energy_bound hh hw (energy_orbit h.evolution hw')

end Toda.Transfer
