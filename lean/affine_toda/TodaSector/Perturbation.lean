module

public import TodaSector.Vacuum
public import TodaSector.Result

/-! From a self-adjoint vacuum and a bounded, possibly non-self-adjoint perturbation to the heat contour. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

open Toda.Generation (CZero Realizes)
open scoped InnerProductSpace
variable {P : E →ₗ.[ℂ] E} {μ : ℝ}
variable (p : IsSelfAdjoint P) (m : 0 ≤ μ) (bnd : Floor P μ)
include p m bnd

theorem bounded_perturbation (D : E →L[ℂ] E) (q : ‖D‖ ≤ v) :
    ∃ (A : E →ₗ.[ℂ] E) (U : ℝ → E →L[ℂ] E),
      Realizes (fun x y => graph P x (y - D x)) A ∧ CZero (fun x y => graph P x (y - D x)) U ∧
      Sectorial A (μ-v) v ∧
      ∀ a c t : ℝ, a < μ-v → v < c → 0 < t → heatIntegral A a c t = U t := by
  refine sectorial_heat (vacuum_sharp p m bnd) ?_ D q
  rintro x _ ⟨hx,rfl⟩ h
  have g := bnd ⟨x,hx⟩
  change μ * ‖x‖^2 ≤ _ at g
  rw [h,one_pow,mul_one] at g
  exact ⟨g,p.isFormalAdjoint.im_inner_self_apply ⟨x,hx⟩⟩

variable [SecondCountableTopology E]

theorem relative_perturbation (D : E →L[ℂ] E) (q : ‖D‖ ≤ v) :
    ∃ (A B : E →ₗ.[ℂ] E) (U V : ℝ → E →L[ℂ] E),
      Realizes (fun x y => graph P x (y - D x)) A ∧ Realizes (graph P) B ∧
      CZero (fun x y => graph P x (y - D x)) U ∧ CZero (graph P) V ∧
      Sectorial A (μ-v) v ∧ Sectorial B (μ-v) v ∧
      ∀ (w : ℂ), w ∉ halfStrip (μ-v) v → Summable (R B w - R A w).singularValue →
      ∀ a c t : ℝ, a < μ-v → v < c → 0 < t →
        Schatten.HasTrace (U t - V t)
          (phaseIntegral (fun z => Schatten.trace (R B z - R A z)) a c t) := by
  have hv := (norm_nonneg _).trans q
  obtain ⟨A,U,f,u,s,_⟩ := bounded_perturbation p m bnd D q
  obtain ⟨B,V,g,j,r,_⟩ := bounded_perturbation p m bnd 0 (by simpa using hv : ‖(0 : E →L[ℂ] E)‖ ≤ v)
  simp only [zero_apply,sub_zero] at g j
  refine ⟨A,B,U,V,f,g,u,j,s,r,?_⟩
  intro w hw h a c t ha hc ht
  exact relative_heat s r ha hc (hv.trans_lt hc) ht (s.inverse w hw).1 (r.inverse w hw).1 h f u g j

end Toda.Sector
