module

public import TodaSchatten.Trace
public import TodaSector.Base

/-! An integrable majorant for the nuclear gauge controls finite-rank
tests of a Bochner integral taken in operator norm. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open MeasureTheory InnerProductSpace
open scoped InnerProductSpace ENNReal
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

theorem finite_pair_bound {A : E →L[ℂ] E} (ha : A.nuclearENorm ≠ ∞)
    {k : ℕ} (x : Fin k → E) (v : Fin k → E →L[ℂ] ℂ)
    (hf : ‖∑ i, (v i).smulRight (x i)‖ ≤ 1) :
    ‖∑ i, v i (A (x i))‖ ≤ A.nuclearENorm.toReal := by
  classical
  let F := ∑ i, (v i).smulRight (x i)
  let V := Submodule.span ℂ (Set.range x)
  have : FiniteDimensional ℂ V := FiniteDimensional.span_of_finite ℂ (Set.finite_range x)
  let b := stdOrthonormalBasis ℂ V
  let e := fun j => (b j).val
  have h : Orthonormal ℂ e := by
    rw [orthonormal_iff_ite]
    exact orthonormal_iff_ite.mp b.orthonormal
  have id (i : Fin k) : ∑ j, ⟪e j,x i⟫_ℂ • e j = x i := by
    let y : V := ⟨x i,Submodule.subset_span ⟨i,rfl⟩⟩
    have p := congrArg V.subtype (b.sum_repr' y)
    rw [map_sum] at p
    simp only [map_smul] at p
    exact p
  have eq : ∑ j, ⟪e j,F (A (e j))⟫_ℂ = ∑ i, v i (A (x i)) := by
    simp only [F,sum_apply,ContinuousLinearMap.smulRight_apply,
      inner_sum,inner_smul_right]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => ?_
    have p := congrArg (fun z => v i (A z)) (id i)
    simpa only [map_sum,map_smul,smul_eq_mul,mul_comm] using p
  rw [← eq]
  exact Schatten.diagonal_bound h ha (F := F) hf

variable [CompleteSpace E] {F : ℝ → E →L[ℂ] E} {d : ℝ → ℂ} {μ : Measure ℝ} {m : ℝ → ℝ}

theorem integral_class (i : Integrable F μ) (h : ∀ᵐ x ∂μ, Schatten.HasTrace (F x) (d x))
    (b : ∀ᵐ x ∂μ, (F x).nuclearENorm.toReal ≤ m x) (j : Integrable m μ) :
    Heat.TraceClass (∫ x, F x ∂μ) := by
  refine ⟨∫ x, m x ∂μ,fun k x v hf => ?_⟩
  let L : (E →L[ℂ] E) →L[ℂ] ℂ :=
    ∑ p, (v p).comp (ContinuousLinearMap.apply ℂ E (x p))
  have e (A : E →L[ℂ] E) : L A = ∑ p, v p (A (x p)) := by
    simp only [L,sum_apply,ContinuousLinearMap.comp_apply,ContinuousLinearMap.apply_apply]
  rw [← e,← L.integral_comp_comm i]
  refine norm_integral_le_of_norm_le j ?_
  filter_upwards [h,b] with y hy by'
  rw [e]
  exact (finite_pair_bound ((F y).nuclearENorm_ne_top_iff_summable.mpr hy.singular)
    x v hf).trans by'

end Toda.Sector
