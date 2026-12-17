module

public import TodaChannel.Level
public import TodaChannel.ResidueFubini

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

theorem phase_pair (ha : a < M^2) (hc : 0 < c) (ht : 0 < t)
    (hb : 0 < b.re) (hw : Encloses a c (energy M b)) :
    Good a c t (pairPhase M b) ∧ phaseIntegral (pairPhase M b) a c t =
    weight t (energy M b) - ∫ k : ℝ in Ioi 0, density b k * weight t ↑(wave M k) := by
  have r := phase_continuum ha hc ht (E := wave M) (g := density b)
    (by unfold wave; fun_prop) (fun k => le_add_of_nonneg_right (sq_nonneg k)) (poisson_int hb)
  obtain ⟨i,e⟩ := phase_subtract hc ht (pole_good hw) r.1
  rw [phase_pole hw.1 hw.2 ht,r.2] at e
  exact ⟨i,e⟩

variable {X : ℂ → ℂ} {D : Divisor X}

theorem phase_level (h : enclosesLevel a c M D) (hc : 0 < c) (ht : 0 < t) :
    Good a c t (levelPhase M D) ∧ phaseIntegral (levelPhase M D) a c t = evaluated M t D := by
  have p (b : ℂ) (hb : b ∈ D.roots) := phase_pair h.1 hc ht (D.pos b hb) (h.2 b hb)
  have u (b : ℂ) (hb : b ∈ D.roots) := phase_scale hc ht (D.ord b : ℂ) (p b hb).1
  obtain ⟨i,e⟩ := phase_sum hc ht D.roots
    (F := fun b z => (D.ord b : ℂ) * pairPhase M b z) (fun b hb => (u b hb).1)
  refine ⟨i,e.trans ?_⟩
  rw [evaluated,discrete,(continuum_sum D M ht).2,← sub_eq_add_neg,← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun b hb => ?_
  rw [(u b hb).2,(p b hb).2,mul_sub]

theorem single_level (h : enclosesLevel a c M D) (hc : 0 < c) (ht : 0 < t) :
    phaseIntegral (logDeriv (X ∘ momentum M)) a c t = evaluated M t D :=
  (phase_change hc ht (fun _ hz => (on_frame D h hc hz).2.2)).trans (phase_level h hc ht).2

end Toda.Channel
