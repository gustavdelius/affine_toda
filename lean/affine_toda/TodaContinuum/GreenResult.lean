module

public import TodaContinuum.GreenFrame
public import TodaContinuum.IntegralPais

/-! A Jost–Pais identity for a finite system with a compactly supported,
continuous, complex symmetric rank-one interaction. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Complex Set MeasureTheory Filter Topology Toda.Wronskian
variable {A : ℝ} {C : Type*} [DecidableEq C] {κ : C → ℂ} {P Y Z : C → ℝ → ℂ}

variable [Fintype C]

theorem compact_frame {d : C → ℂ} {w : ℂ} (ha : -A ≤ A) (p : Bump A P)
    (h : ∀ i, 0 < (κ i).re) (disp : ∀ i, κ i ^ 2 = d i - w) :
    ∃ f g : C → Wave C,
      Jost.Frame (potential d P) w κ (axes C) f g ∧
      Pais.Quadrature κ f g (Fredholm.det (box A) (Fredholm.greenKernel κ P P)) ∧
      Fredholm.det (box A) (Fredholm.greenKernel κ P P) =
        (Jost.table f g 0).det / (Jost.free κ (Equiv.refl C)).det := by
  have k (i) : κ i ≠ 0 := by
    intro e
    have r := h i
    simp [e] at r
  obtain ⟨Y,Z,v⟩ := columns κ ha (box_support A) p.c p.c
  have z : box A {0} = 0 := measure_singleton _
  have q := Fredholm.quadrature ha (box_support A) z v (cut A κ P Y Z k)
  exact ⟨_,_,frame p k disp v,q,Pais.jost_pais h q⟩

end Toda.Green
