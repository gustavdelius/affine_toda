module

public import TodaResolvent.PaisWronskian
public import Mathlib.Topology.Instances.Matrix

/-! The cut is fixed at zero. Passage to the limit needs only the two
jets at this cut and convergence of the Fredholm discretization. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Filter Topology Toda.Wronskian

structure Grid (C : Type*) where
  n : ℕ
  x : Fin n → ℝ
  P : Matrix (Fin n) C ℂ
  Q : Matrix C (Fin n) ℂ

variable {C : Type*} [Fintype C] [DecidableEq C] {κ : C → ℂ} {f g : C → Wave C} {D : ℂ}

def sampled (κ : C → ℂ) (m : Grid C) := (1 + kernel κ m.x m.P m.Q).det

structure Approximates (κ : C → ℂ) (f g : C → Wave C) (a : ℕ → Grid C) : Prop where
  left : ∀ b i, Tendsto (fun j => lval κ (a j).x (a j).P (a j).Q b i)
    atTop (𝓝 ((f b).f i 0))
  leftD : ∀ b i, Tendsto (fun j => lslope κ (a j).x (a j).P (a j).Q b i)
    atTop (𝓝 ((f b).d i 0))
  right : ∀ b i, Tendsto (fun j => rval κ (a j).x (a j).P (a j).Q b i)
    atTop (𝓝 ((g b).f i 0))
  rightD : ∀ b i, Tendsto (fun j => rslope κ (a j).x (a j).P (a j).Q b i)
    atTop (𝓝 ((g b).d i 0))

def Quadrature (κ : C → ℂ) (f g : C → Wave C) (D : ℂ) : Prop :=
  ∃ a : ℕ → Grid C, Approximates κ f g a ∧ Tendsto (fun j => sampled κ (a j)) atTop (𝓝 D)

theorem wr_limit {a : ℕ → Grid C} (h : Approximates κ f g a) :
    Tendsto (fun j => wr κ (a j).x (a j).P (a j).Q) atTop (𝓝 (Toda.Jost.table f g 0)) := by
  refine tendsto_pi_nhds.mpr fun b => tendsto_pi_nhds.mpr fun c => ?_
  simp only [wr, Toda.Jost.table, W, Matrix.of_apply]
  exact tendsto_finsetSum Finset.univ fun i _ =>
    ((h.left b i).mul (h.rightD c i)).sub ((h.leftD b i).mul (h.right c i))

theorem limit_ratio {a : ℕ → Grid C} (hk : ∀ c, 0 < (κ c).re)
    (h : Approximates κ f g a) :
    Tendsto (fun j => sampled κ (a j)) atTop
      (𝓝 ((Toda.Jost.table f g 0).det / (Toda.Jost.free κ (Equiv.refl C)).det)) := by
  have d : Continuous (fun A : Matrix C C ℂ => A.det) := continuous_id.matrix_det
  simp only [sampled, mesh_ratio _ _ _ _ hk]
  exact ((d.tendsto _).comp (wr_limit h)).div_const _

theorem jost_pais (hk : ∀ c, 0 < (κ c).re) (h : Quadrature κ f g D) :
    D = (Toda.Jost.table f g 0).det / (Toda.Jost.free κ (Equiv.refl C)).det := by
  obtain ⟨_,ha,hd⟩ := h
  exact tendsto_nhds_unique hd (limit_ratio hk ha)

end Toda.Pais
