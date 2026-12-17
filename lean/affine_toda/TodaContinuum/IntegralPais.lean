module

public import TodaContinuum.IntegralGreen
public import TodaContinuum.GreenFinish

/-! Matrix Jost–Pais on compact support, starting with the integral
equations and cut values. All meshes and all limits are constructed. -/
@[expose] public section
noncomputable section
namespace Toda.Fredholm
open Filter Topology MeasureTheory Toda.Green Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ}
    {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}

open Toda.Wronskian
variable {C : Type*} [Fintype C] [DecidableEq C] {A : ℝ} {κ : C → ℂ}
  {P Q Y Z : C → ℝ → ℂ} {f g : C → Wave C}

theorem quadrature (h : -A ≤ A) (s : ∀ᵐ y ∂μ, y ∈ Set.Icc (-A) A) (z : μ {0} = 0)
    (v : Volterra κ P Q μ A Y Z) (cut : Cut κ P Q μ Y Z f g) :
    Quadrature κ f g (det μ (greenKernel κ P Q)) := by
  obtain ⟨N,x,l,m⟩ := mesh_exists h s
  exact ⟨_,Green.approximates m z v cut,(green_limit κ m v.p v.q).2⟩

theorem jost_pais (h : -A ≤ A) (s : ∀ᵐ y ∂μ, y ∈ Set.Icc (-A) A) (z : μ {0} = 0)
    (hk : ∀ c, 0 < (κ c).re) (v : Volterra κ P Q μ A Y Z) (cut : Cut κ P Q μ Y Z f g) :
    det μ (greenKernel κ P Q) =
      (Jost.table f g 0).det / (Jost.free κ (Equiv.refl C)).det :=
  Pais.jost_pais hk (quadrature h s z v cut)

end Toda.Fredholm
