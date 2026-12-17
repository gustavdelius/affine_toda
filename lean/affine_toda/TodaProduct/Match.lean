module

public import TodaProduct.Estimate
public import TodaProduct.Canonical

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

theorem canonical_minimal {m : ℂ → ℕ}
    (h : Summable fun μ : ℂ => (m μ : ℝ) * ‖μ‖) : Minimal (canonical m) := by
  refine minimal_limit (fun i => norm_nonneg _) (copies_sum h) ?_
  intro z
  refine ⟨fun s => ∏ i ∈ s, (1 + z * i.1), canonical_copies h z, fun s => ?_⟩
  rw [norm_prod]
  refine Finset.prod_le_prod₀ (fun _ _ => norm_nonneg _) fun i _ => ?_
  exact (norm_add_le _ _).trans (by rw [norm_one,norm_mul])

theorem normalized_order {f : ℂ → ℂ} (a : AnalyticOnNhd ℂ f univ) (u : f 0 = 1) :
    meromorphicOrderAt f 0 = 0 := by
  have b := a 0 (mem_univ _)
  exact (tendsto_ne_zero_iff_meromorphicOrderAt_eq_zero b.meromorphicAt).mp
    ⟨f 0,by rw [u]; exact one_ne_zero,b.continuousAt.continuousWithinAt⟩

theorem same_orders (h : Summable A.singularValue)
    (s : Summable fun μ : ℂ => (mult A μ : ℝ) * ‖μ‖) (z : ℂ) :
    meromorphicOrderAt (Mult.coupling A) z = meromorphicOrderAt (canonical (mult A)) z := by
  by_cases hz : z = 0
  · subst z
    exact (normalized_order (Fred.coupling_entire h) (by simp [Fred.det_zero])).trans
      (normalized_order (canonical_entire s) (canonical_zero _)).symm
  rw [canonical_order s hz,mult,ite_eq_right (neg_ne_zero.mpr (inv_ne_zero hz))]
  exact (Mult.coupling_order h hz).2

end Toda.ProdDet
