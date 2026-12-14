import GridOrbit
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {A : ℕ → H →L[ℂ] H} {q : ℕ → ℕ} {U : ℝ → H →L[ℂ] H}

theorem GridLimit.reflects (h : GridLimit A q U) {S : H →L[ℂ] H}
    (hs : ∀ i x y, inner ℂ (A i x) (S y) = inner ℂ x (S (A i y))) :
    Reflects U S := by
  have hm (i k : ℕ) (x y : H) : inner ℂ ((A i^k) x) (S y) =
      inner ℂ x (S ((A i^k) y)) := by
    induction k generalizing y with
    | zero => simp
    | succ k ih =>
      calc
        _ = inner ℂ (A i ((A i^k) x)) (S y) := by rw [pow_succ']; rfl
        _ = inner ℂ x (S ((A i^k) (A i y))) := (hs i _ _).trans (ih _)
        _ = _ := by rw [pow_succ]; rfl
  intro t ht x y
  exact tendsto_nhds_unique_of_eventuallyEq ((h.at_time ht x).inner tendsto_const_nhds)
    (tendsto_const_nhds.inner (S.continuous.continuousAt.tendsto.comp (h.at_time ht y)))
    (Eventually.of_forall fun i => hm i _ x y)

variable [CompleteSpace H]

theorem Leading.power {T : H →L[ℂ] H} {s : ℝ} (hs : Leading T s) (n : ℕ) :
    Leading (T^n) (s^n) := by
  refine ⟨pow_pos hs.1 _,?_,fun z hz => ?_⟩
  · obtain ⟨x,hx,he⟩ := unit_vector hs
    apply Module.End.hasEigenvalue_of_hasEigenvector (x := x)
    exact ⟨Module.End.mem_eigenspace_iff.mpr (he n),norm_ne_zero_iff.mp (by simp [hx])⟩
  · rw [spectrum.map_pow_of_nonempty ⟨_,leading_mem hs⟩] at hz
    obtain ⟨w,hw,he⟩ := hz
    change w^n = z at he
    rw [← he,norm_pow]
    exact pow_le_pow_left₀ (norm_nonneg _) (hs.2.2 _ hw) _

theorem GridLimit.vacuum [Nontrivial H] (h : GridLimit A q U)
    (hc : ∀ i, IsCompactOperator (A i))
    {d : ℕ → ℝ} (hd : ∀ i, Leading (A i) (d i)) (hb : ∀ i, 1 ≤ d i)
    (hl : Tendsto (fun i => A i ^ (q i+1)) atTop (𝓝 (U 1))) :
    ∃ (E₀ : ℝ) (v : H), E₀ ≤ 0 ∧ ‖v‖ = 1 ∧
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
  have hn : 1 ≤ ρ := ge_of_tendsto hr (Eventually.of_forall fun i => one_le_pow₀ (hb i))
  have hρ := zero_lt_one.trans_le hn
  have hh : Leading (U 1) ρ :=
    ⟨hρ,(ht.hasEigenvalue_iff_mem_spectrum (Complex.ofReal_ne_zero.mpr hρ.ne')).mpr hs,hm⟩
  obtain ⟨v,hv,he⟩ := h.orbit hd hl ht hρ hr
  refine ⟨-Real.log ρ,v,neg_nonpos.mpr (Real.log_nonneg hn),hv,?_,(energy_iff _ _ _).mpr ?_,?_⟩
  · exact (hr.log hρ.ne').neg.congr' (Eventually.of_forall fun i => by
      simp only [Real.log_pow,Nat.cast_succ,neg_mul])
  · simpa using vacuum_derivative he
  · intro E w hw hw'
    rw [energy_iff,← neg_smul] at hw'
    exact energy_bound hh hw (energy_orbit h.evolution hw')

end Toda.Transfer
