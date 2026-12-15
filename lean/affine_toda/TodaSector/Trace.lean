module

public import TodaSector.FourierIntegral
public import TodaSector.RectIntegral

/-! Linearity and integration of the Hilbert trace. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

open Toda.Schatten (HasTrace)
open TauCeti.OperatorIdealFamily

variable {B D : E →L[ℂ] E} {r s : ℂ}

theorem trace_sub (p : HasTrace B r) (q : HasTrace D s) : HasTrace (B-D) (r-s) := by
  have h := ((schatten ℂ 1 le_rfl).operatorGauge E E).finiteSubmodule.sub_mem p.schatten q.schatten
  refine ⟨Schatten.singular_iff.mp (Schatten.schatten_iff.mpr h),?_⟩
  intro ι e
  simp only [sub_apply,inner_sub_right]
  exact (p.basis e).sub (q.basis e)

theorem trace_smul (k : ℂ) (p : HasTrace B r) : HasTrace (k • B) (k • r) := by
  have h := ((schatten ℂ 1 le_rfl).operatorGauge E E).finiteSubmodule.smul_mem k p.schatten
  refine ⟨Schatten.singular_iff.mp (Schatten.schatten_iff.mpr h),?_⟩
  intro ι e
  simpa only [smul_apply,inner_smul_right,smul_eq_mul] using (p.basis e).const_smul k

variable [SecondCountableTopology E] {F : ℝ → E →L[ℂ] E} {d : ℝ → ℂ} {μ : Measure ℝ} {m : ℝ → ℝ}

theorem trace_integral (i : Integrable F μ) (h : ∀ᵐ x ∂μ, HasTrace (F x) (d x))
    (b : ∀ᵐ x ∂μ, (F x).nuclearENorm.toReal ≤ m x) (j : Integrable m μ) :
    HasTrace (∫ x, F x ∂μ) (∫ x, d x ∂μ) :=
  ⟨Schatten.singular_iff.mp (integral_class i h b j),fun e => integral_basis i h b j e⟩

end Toda.Sector
