module

public import TodaSheet.ModeDiff
public import TodaContinuum.Fourier
public import TodaContinuum.PhysicalScalar

/-! No whole-line L² solutions of the homogeneous free equation exist,
even at thresholds. This assertion includes the constant Fourier mode. -/
@[expose] public section
noncomputable section
namespace Toda.FreeMode
open Filter MeasureTheory Toda.Domain Toda.WeakDomain Toda.Modal Toda.Spectrum
open Matrix
variable {h : ℕ} [NeZero h] {m : ℝ} {z : ℂ}

theorem constant_potential (h : ℕ) [NeZero h] (m : ℝ) :
    Potential (fun _ i j => Physical.free h m i j) :=
  ⟨fun _ _ => continuous_const,fun _ _ => ⟨_,tendsto_const_nhds⟩,fun _ _ => ⟨_,tendsto_const_nhds⟩⟩

theorem diagonal_zero {f : FieldVec (ZMod h)} {D : ZMod h → ℂ}
    (r : f ∈ twice (ZMod h)) (l : L2 f)
    (e : op (fun _ i j => Matrix.diagonal D i j) z f = 0) : f = 0 := by
  have p : Potential (fun _ i j => Matrix.diagonal D i j) :=
    ⟨fun _ _ => continuous_const,fun _ _ => ⟨_,tendsto_const_nhds⟩,fun _ _ => ⟨_,tendsto_const_nhds⟩⟩
  have d := graph_domain p z (f := f) (fun i => (r i).1)
    (fun i => (r i).2.1) (fun i => (r i).2.2) l (by rw [e]; exact fun _ => MemLp.zero)
  funext i
  apply Physical.free_scalar (z := z-D i) (l i) (d i).first (fun x => ((r i).1 x).hasDerivAt)
  intro x
  have a : applyV (fun _ j k => Matrix.diagonal D j k) f i x = D i * f i x := by
    simp [applyV,Matrix.diagonal_apply]
  have q := congrFun (congrFun e i) x
  rw [op,a,Pi.zero_apply,Pi.zero_apply] at q
  refine ((r i).2.1 x).hasDerivAt.congr_deriv ?_
  linear_combination -q

theorem free_unique {u : State (ZMod h)}
    (g : Graph (fun _ i j => Physical.free h m i j) z u 0) : u = 0 := by
  obtain ⟨f,a,b⟩ := realized (constant_potential h m) (z := z) (u := u) 0 (by simpa using g)
  have t := mul_nonsing_inv _ (nonsingular h)
  have e := Modal.equation t f.property.1 b
  let D := fun i : ZMod h => ((0:ℝ):ℂ) + Modal.rate m 0 i ^ 2
  have diag : change (modes h)⁻¹ (modes h) (fun _ i j => Physical.free h m i j) =
      (fun _ i j => Matrix.diagonal D i j) := by
    funext x i j
    exact congrFun (congrFun (diagonalize h m 0) i) j
  rw [diag] at e
  have r : mix (modes h)⁻¹ f.val ∈ twice (ZMod h) :=
    fun i => ⟨(Modal.regular (modes h)⁻¹ f.property.1 i).1,
      (Modal.regular (modes h)⁻¹ f.property.1 i).2.1,(Modal.regular (modes h)⁻¹ f.property.1 i).2.2.1⟩
  have l : L2 (mix (modes h)⁻¹ f.val) := fun i =>
    memLp_finsetSum Finset.univ (f := fun j x => (modes h)⁻¹ i j * f.val j x)
      (fun j _ => (f.property.2 j).const_mul _)
  have w : f = 0 := Subtype.ext (Modal.inject t (diagonal_zero r l e))
  rw [← a,w,map_zero]

end Toda.FreeMode
