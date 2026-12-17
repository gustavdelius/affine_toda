import Persist
import BlockRadius
open Filter Topology Toda.Cylinder
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]

theorem compact_radius [Nontrivial H] {U : ℕ → H →L[ℂ] H} {T : H →L[ℂ] H} {r : ℕ → ℝ}
    (ht : Tendsto U atTop (𝓝 T)) (hc : IsCompactOperator T)
    (hr : ∀ n, 0 < r n) (hs : ∀ n, (r n : ℂ) ∈ spectrum ℂ (U n))
    (hu : ∀ n, ∀ z ∈ spectrum ℂ (U n), ‖z‖ ≤ r n) :
    ∃ ρ : ℝ, 0 ≤ ρ ∧ Tendsto r atTop (𝓝 ρ) ∧ (ρ:ℂ) ∈ spectrum ℂ T ∧
      ∀ z ∈ spectrum ℂ T, ‖z‖ ≤ ρ := by
  obtain ⟨B,hB⟩ := ht.norm.bddAbove_range
  have hb (n : ℕ) : r n ∈ Set.Icc 0 B := by
    have h := spectrum.norm_le_norm_of_mem (hs n)
    rw [Complex.norm_real,Real.norm_eq_abs,abs_of_pos (hr n)] at h
    exact ⟨(hr n).le,h.trans (hB ⟨n,rfl⟩)⟩
  have step (f : ℕ → ℕ) (hf : Tendsto f atTop atTop) :
      ∃ g : ℕ → ℕ, ∃ x : ℝ, Tendsto (fun i => r (f (g i))) atTop (𝓝 x) ∧
        (x:ℂ) ∈ spectrum ℂ T ∧ 0 ≤ x ∧ ∀ z ∈ spectrum ℂ T, ‖z‖ ≤ x := by
    obtain ⟨x,hx,g,hg,hl⟩ := isCompact_Icc.tendsto_subseq (x := r ∘ f) (fun n => hb (f n))
    have hv := ht.comp (hf.comp hg.tendsto_atTop)
    exact ⟨g,x,hl,peripheral_limit hv (fun i => hs (f (g i))) hl,
      hx.1,compact_control hv hc hl hx.1 (fun i => hu (f (g i)))⟩
  obtain ⟨_,ρ,_,hρ,hpos,hmax⟩ := step id tendsto_id
  have hv : Tendsto r atTop (𝓝 ρ) := by
    refine tendsto_of_subseq_tendsto fun f hf => ?_
    obtain ⟨g,x,hl,hx,hxp,hxm⟩ := step f hf
    have h1 := hmax _ hx
    have h2 := hxm _ hρ
    rw [Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg hxp] at h1
    rw [Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg hpos] at h2
    exact ⟨g,(le_antisymm h1 h2) ▸ hl⟩
  exact ⟨ρ,hpos,hv,hρ,hmax⟩

variable {R J : Type} [Fintype R] [DecidableEq R] [Fintype J]
  {U : ℝ → H →L[ℂ] H}

/-- The lower bound is needed at time one only. -/
structure NormLimit (R J : Type) [Fintype R] [DecidableEq R] (U : ℝ → H →L[ℂ] H)
    [Fintype J] where
  b : ℕ → ℕ → Cutoff R J H
  duration : ∀ n i, (((b n i).steps:ℝ)+1) * (b n i).mesh = dt n
  limit : ∀ n, Tendsto (fun i => (b n i).op) atTop (𝓝 (U (dt n)))
  lower : ∃ δ : ℝ, 0 < δ ∧ ∀ᶠ i in atTop, δ ≤ (b 0 i).radius

theorem NormLimit.compact (a : NormLimit R J U) (n : ℕ) :
    IsCompactOperator (U (dt n)) :=
  isCompactOperator_of_tendsto (a.limit n)
    (Eventually.of_forall fun i => (a.b n i).spectral_data.1)

theorem NormLimit.radii [Nontrivial H] (a : NormLimit R J U) (n : ℕ) :
    ∃ r : ℝ, 0 ≤ r ∧ Tendsto (fun i => (a.b n i).radius) atTop (𝓝 r) ∧
      (r:ℂ) ∈ spectrum ℂ (U (dt n)) ∧ ∀ z ∈ spectrum ℂ (U (dt n)), ‖z‖ ≤ r :=
  compact_radius (a.limit n) (a.compact n) (fun i => (a.b n i).spectral_data.2.1)
    (fun i => (a.b n i).spectral_data.2.2) (fun i => (a.b n i).block_max)

theorem NormLimit.leading [Nontrivial H] (a : NormLimit R J U) (h : Evolution U) (n : ℕ) :
    ∃ r, Leading (U (dt n)) r ∧
      Tendsto (fun i => (a.b n i).energy (dt n)) atTop (𝓝 (-Real.log r / dt n)) := by
  obtain ⟨δ,hd,hl⟩ := a.lower
  obtain ⟨s,_,ht,hs,_⟩ := a.radii 0
  have hp := hd.trans_le (ge_of_tendsto ht hl)
  obtain ⟨r,_,htr,hm,hmax⟩ := a.radii n
  rw [show dt 0 = 1 by simp [dt],time_one h n,spectrum.map_pow_of_nonempty ⟨_,hm⟩] at hs
  obtain ⟨z,hz,he⟩ := hs
  change z^(n+1) = (s:ℂ) at he
  have hn : z ≠ 0 := by
    intro e
    rw [e,zero_pow (Nat.succ_ne_zero _)] at he
    exact (Complex.ofReal_ne_zero.mpr hp.ne') he.symm
  have hrp := (norm_pos_iff.mpr hn).trans_le (hmax _ hz)
  refine ⟨r,⟨hrp,((a.compact n).hasEigenvalue_iff_mem_spectrum
    (Complex.ofReal_ne_zero.mpr hrp.ne')).mpr hm,hmax⟩,?_⟩
  exact ((htr.log hrp.ne').neg.div_const _).congr'
    (Eventually.of_forall fun i => ((a.b n i).energy_eq (a.duration n i)).symm)

end Toda.Transfer
