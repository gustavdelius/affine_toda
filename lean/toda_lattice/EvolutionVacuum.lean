import CommonVacuum
import KreinLimit
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Complex.RealDeriv
open Filter Topology Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer

variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {U : ℝ → H →L[ℂ] H} {ρ : ℝ}

theorem vacuum_derivative {v : H}
    (hv : ∀ t : ℝ, 0 ≤ t → U t v = (Real.exp (t * Real.log ρ) : ℂ) • v) :
    HasDerivWithinAt (fun t => U t v) ((Real.log ρ : ℂ) • v) (Set.Ici 0) 0 := by
  have h : HasDerivAt (fun t : ℝ => Real.exp (t * Real.log ρ)) (Real.log ρ) 0 := by
    simpa using ((hasDerivAt_id' (0:ℝ)).mul_const (Real.log ρ)).exp
  exact (h.ofReal_comp.smul_const v).hasDerivWithinAt.congr (fun t ht => hv t ht) (hv 0 le_rfl)

variable [CompleteSpace H]

theorem energy_bound (hρ : Leading (U 1) ρ) {E : ℂ} {v : H} (hv : v ≠ 0)
    (he : ∀ t : ℝ, 0 ≤ t → U t v = Complex.exp (-(t:ℂ) * E) • v) :
    -Real.log ρ ≤ E.re := by
  have hm : Complex.exp (-E) ∈ spectrum ℂ (U 1) := by
    rw [ContinuousLinearMap.spectrum_eq]
    apply Module.End.HasEigenvalue.mem_spectrum
    apply Module.End.hasEigenvalue_of_hasEigenvector (x := v)
    refine ⟨Module.End.mem_eigenspace_iff.mpr ?_,hv⟩
    simpa using he 1 zero_le_one
  have hx := hρ.2.2 _ hm
  rw [Complex.norm_exp,Complex.neg_re] at hx
  have hl := Real.log_le_log (Real.exp_pos _) hx
  rw [Real.log_exp] at hl
  linarith

variable {J R : Type} [Fintype R] [DecidableEq R] [Fintype J] [Nontrivial H]

/-- One approximation sequence per time 1/(n+1), on a common Hilbert space. -/
structure Approximation (R J : Type) [Fintype R] [DecidableEq R] (U : ℝ → H →L[ℂ] H)
    [Fintype J] where
  b : ℕ → ℕ → Cutoff R J H
  C : ℕ → ℝ
  nonzero : ∀ n, U (dt n) ≠ 0
  duration : ∀ n i, (((b n i).steps:ℝ)+1) * (b n i).mesh = dt n
  limit : ∀ n, Tendsto (fun i => (b n i).op) atTop (𝓝 (U (dt n)))
  control : ∀ n i k : ℕ, ‖(b n i).op^k‖ ≤ C n * (b n i).radius^k

theorem leading_time (a : Approximation R J U) (n : ℕ) :
    ∃ r, Leading (U (dt n)) r ∧
      Tendsto (fun i => (a.b n i).energy (dt n)) atTop (𝓝 (-Real.log r / dt n)) := by
  obtain ⟨r,hr,hl,hv,hm⟩ := Cutoff.continuum_vacuum (a.b n) (dt_pos n) (a.duration n)
    (a.nonzero n) (a.limit n) (a.control n)
  refine ⟨r,⟨hr,hv,fun z hz => ?_⟩,hl⟩
  by_cases he : z = 0
  · simpa [he] using hr.le
  have h := hm z hz he
  rw [Complex.div_ofReal_re,Complex.neg_re,Complex.log_re,div_le_div_iff_of_pos_right
    (dt_pos n),neg_le_neg_iff] at h
  exact (Real.log_le_log_iff (norm_pos_iff.mpr he) hr).mp h

theorem evolution_vacuum (h : Evolution U) (a : Approximation R J U) :
    ∃ (E₀ : ℝ) (v : H), ‖v‖ = 1 ∧
      Tendsto (fun i => (a.b 0 i).energy 1) atTop (𝓝 E₀) ∧
      (∀ t : ℝ, 0 ≤ t → U t v = (Real.exp (-t * E₀) : ℂ) • v) ∧
      HasDerivWithinAt (fun t => U t v) (-(E₀:ℂ) • v) (Set.Ici 0) 0 ∧
      ∀ (E : ℂ) (w : H), w ≠ 0 → (∀ t : ℝ, 0 ≤ t → U t w =
        Complex.exp (-(t:ℂ) * E) • w) → E₀ ≤ E.re := by
  have hz : dt 0 = 1 := by simp [dt]
  have hh := leading_time a 0
  rw [hz] at hh
  obtain ⟨r,hr,hl⟩ := hh
  have hc := isCompactOperator_of_tendsto (a.limit 0)
    (Eventually.of_forall fun i => (a.b 0 i).spectral_data.1)
  rw [hz] at hc
  obtain ⟨v,hv,he⟩ := common_vacuum h hc hr (fun n => by
    obtain ⟨s,hs,_⟩ := leading_time a n
    exact ⟨s,hs⟩)
  refine ⟨-Real.log r,v,hv,by simpa using hl,?_,?_,fun _ _ hw hf => energy_bound hr hw hf⟩
  · intro t ht
    rw [neg_mul_neg,he t ht]
  · simpa using vacuum_derivative he

end Toda.Transfer
