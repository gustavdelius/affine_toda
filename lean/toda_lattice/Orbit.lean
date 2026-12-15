import EvolutionVacuum
open Filter Topology Set
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {U : ℝ → H →L[ℂ] H} {E : ℂ} {v : H}

theorem orbit_continuous (h : Evolution U) (v : H) :
    ContinuousOn (fun t => U t v) (Ici 0) := by
  intro t ht
  apply tendsto_of_seq_tendsto
  intro f hf
  obtain ⟨hl,hm⟩ := tendsto_nhdsWithin_iff.mp hf
  have he : (fun i => max (f i) 0) =ᶠ[atTop] f := hm.mono fun i hi => max_eq_left hi
  refine (h.joint _ (fun _ => v) t v (fun i => le_max_right (f i) 0)
    (hl.congr' he.symm) tendsto_const_nhds).congr' ?_
  filter_upwards [he] with i hi
  exact congrArg (fun t => U t v) hi

theorem orbit_derivative (h : Evolution U)
    (hd : HasDerivWithinAt (fun t => U t v) (-E • v) (Ici 0) 0) (s : ℝ) (hs : 0 ≤ s) :
    HasDerivWithinAt (fun t => U t v) (-E • U s v) (Ici s) s := by
  have hh : HasDerivWithinAt (fun t => t-s) 1 (Ici s) s :=
    ((hasDerivAt_id' s).sub_const s).hasDerivWithinAt
  have he := hd.scomp_of_eq s hh (fun y hx => show 0 ≤ y-s from sub_nonneg.mpr (show s ≤ y from hx)) (sub_self s).symm
  rw [one_smul] at he
  have hf := ((U s).restrictScalars ℝ).hasFDerivAt.comp_hasDerivWithinAt s he
  change HasDerivWithinAt _ (U s (-E • v)) _ _ at hf
  rw [map_smul] at hf
  have ha (t : ℝ) (ht : t ∈ Ici s) : U t v = U s (U (t-s) v) := by
    rw [← mul_apply_eq_comp,← h.add _ _ hs (sub_nonneg.mpr (show s ≤ t from ht)),show s+(t-s)=t by ring]
  exact hf.congr_of_mem ha Set.self_mem_Ici

theorem energy_orbit (h : Evolution U)
    (hd : HasDerivWithinAt (fun t => U t v) (-E • v) (Ici 0) 0) :
    ∀ t : ℝ, 0 ≤ t → U t v = Complex.exp (-(t:ℂ) * E) • v := by
  intro t ht
  let f := fun s : ℝ => Complex.exp ((s:ℂ) * E) • U s v
  have hc : ContinuousOn f (Icc 0 t) :=
    (show Continuous (fun s : ℝ => Complex.exp ((s:ℂ) * E)) by fun_prop).continuousOn.smul
      ((orbit_continuous h v).mono Icc_subset_Ici_self)
  have hd' (s : ℝ) (hs : s ∈ Ico 0 t) : HasDerivWithinAt f 0 (Ici s) s := by
    have he := (((hasDerivAt_id' s).ofReal_comp.mul_const E).cexp.hasDerivWithinAt).smul
      (orbit_derivative h hd s hs.1)
    simpa only [Complex.ofReal_one,one_mul,smul_smul,mul_neg,neg_smul,smul_neg,neg_add_cancel,
      f] using! he
  have he := constant_of_has_deriv_right_zero hc hd' t ⟨ht,le_rfl⟩
  simp [f,h.zero] at he
  have hh := congrArg (fun x : H => (Complex.exp ((t:ℂ)*E))⁻¹ • x) he
  rw [neg_mul,Complex.exp_neg]
  simpa only [inv_smul_smul₀ (Complex.exp_ne_zero _)] using hh

end Toda.Transfer
