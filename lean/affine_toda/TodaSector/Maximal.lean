module

public import TodaSector.RectSector
public import TodaSector.Formula
public import TodaSector.FourierPerturb
public import TauCeti.Topology.Algebra.Module.LinearPMap.Resolvent.Characterization

/-! A sectorial realization for a bounded perturbation of a nonnegative vacuum graph. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

open scoped InnerProductSpace
open Toda.Generation (Realizes Sharp CZero)

/-- The operator of the chapter is -A. Both the sector and the
sharper half-strip resolvent bound hold for this realization. -/
structure Sectorial (A : E →ₗ.[ℂ] E) (α v : ℝ) : Prop where
  dense : Dense (A.domain : Set E)
  closed : A.IsClosed
  numerical : Numerical A α v
  wedge_mem : ∀ x : A.domain, ‖(x:E)‖ = 1 → ⟪(x:E),-A x⟫_ℂ ∈ wedge (α-v-1)
  exterior : ∀ z, z ∉ wedge (α-v-1) → -z ∈ A.resolventSet
  inverse : ∀ z, z ∉ halfStrip α v → -z ∈ A.resolventSet ∧
    ‖R A z‖ ≤ (Metric.infDist z (halfStrip α v))⁻¹

theorem maximal (d : Dense (A.domain : Set E)) (n : Numerical A α v) (l : Left A)
    (hv : 0 ≤ v) : Sectorial A α v := by
  have r := l
  obtain ⟨b,q⟩ := r
  exact ⟨d, LinearPMap.isClosed_of_mem_resolventSet (q ↑(b-1) (by rw [ofReal_re]; linarith)),
    n,numerical_wedge n,fun _ => outside_wedge n l,fun _ h =>
    ⟨outside_halfStrip n l h,distance_bound n l hv h⟩⟩

variable {G : E → E → Prop} {μ : ℝ}

theorem sectorial_heat (res : Sharp G)
    (h : ∀ x y, G x y → ‖x‖ = 1 → μ ≤ (inner ℂ x y).re ∧ (inner ℂ x y).im = 0)
    (D : E →L[ℂ] E) (q : ‖D‖ ≤ v) :
    ∃ (A : E →ₗ.[ℂ] E) (U : ℝ → E →L[ℂ] E),
      Realizes (fun x y => G x (y - D x)) A ∧ CZero (fun x y => G x (y - D x)) U ∧
      Sectorial A (μ-v) v ∧
      ∀ a c t : ℝ, a < μ-v → v < c → 0 < t → heatIntegral A a c t = U t := by
  obtain ⟨B,U,d,p,u,n⟩ := perturb res h D q
  have hv := (norm_nonneg _).trans q
  exact ⟨B,U,p,u,maximal d n (left_exists p u) hv,
    fun _ _ _ ha hc => heat_formula p u (numerical_strip n) ha hc (hv.trans_lt hc)⟩

end Toda.Sector
