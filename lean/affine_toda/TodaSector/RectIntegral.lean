module

public import TodaSchatten.Trace
public import TodaSector.Base

/-! A nuclear majorant allows the Hilbert trace to pass through an
operator-norm Bochner integral, via finite diagonal sums. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Set MeasureTheory Topology
open scoped InnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    {F : ℝ → E →L[ℂ] E} {d : ℝ → ℂ} {μ : Measure ℝ} {m : ℝ → ℝ}

theorem diagonal_cap {A : E →L[ℂ] E} {z : ℂ} (h : Schatten.HasTrace A z)
    {ι : Type} (e : HilbertBasis ι ℂ E) (s : Finset ι) :
    ‖∑ k ∈ s, ⟪e k,A (e k)⟫_ℂ‖ ≤ A.nuclearENorm.toReal := by
  rw [← s.sum_coe_sort (fun k => ⟪e k,A (e k)⟫_ℂ)]
  exact Schatten.diagonal_bound (F := ContinuousLinearMap.id ℂ E)
    (e.orthonormal.comp (fun i : s => i.val) Subtype.val_injective)
    (A.nuclearENorm_ne_top_iff_summable.mpr h.singular) ContinuousLinearMap.norm_id_le

theorem integral_basis [CompleteSpace E] [SecondCountableTopology E]
    (i : Integrable F μ) (h : ∀ᵐ x ∂μ, Schatten.HasTrace (F x) (d x))
    (b : ∀ᵐ x ∂μ, (F x).nuclearENorm.toReal ≤ m x) (j : Integrable m μ)
    {ι : Type} (e : HilbertBasis ι ℂ E) :
    HasSum (fun k => ⟪e k,(∫ x, F x ∂μ) (e k)⟫_ℂ) (∫ x, d x ∂μ) := by
  classical
  have := Det.basis_countable e
  let L := Schatten.diagonal (ContinuousLinearEquiv.refl ℂ E) e
  have eq (s : Finset ι) (A : E →L[ℂ] E) :
      L s A = ∑ k ∈ s, ⟪e k,A (e k)⟫_ℂ :=
    Schatten.diagonal_apply (ContinuousLinearEquiv.refl ℂ E) e s A
  change Tendsto (fun s : Finset ι => ∑ k ∈ s, ⟪e k,(∫ x, F x ∂μ) (e k)⟫_ℂ) atTop
    (𝓝 (∫ x, d x ∂μ))
  apply tendsto_iff_seq_tendsto.mpr
  intro s hs
  have p : Tendsto (fun n => ∫ x, L (s n) (F x) ∂μ) atTop (𝓝 (∫ x, d x ∂μ)) := by
    refine tendsto_integral_of_dominated_convergence m
      (fun n => ((L (s n)).integrable_comp i).aestronglyMeasurable) j (fun n => ?_) ?_
    · filter_upwards [h,b] with x hx bx
      rw [eq]
      exact (diagonal_cap hx e (s n)).trans bx
    filter_upwards [h] with x hx
    simp_rw [eq]
    exact (hx.basis e).comp hs
  refine p.congr' (Eventually.of_forall fun n => ?_)
  exact ((L (s n)).integral_comp_comm i).trans (eq _ _)

end Toda.Sector
