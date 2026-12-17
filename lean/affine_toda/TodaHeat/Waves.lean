module

public import TodaHeat.Derivative
public import TodaHeat.GaussGreen
public import TodaSheet.Local
public import TodaHeat.LaplaceTraceBase

/-! Physical columns and dual rows of the free inverse, with the
interaction assigned to the column. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Complex
open Toda.Classical (particleMass conjugate_mass)
open Toda.Cyclic (κ pole)
open Toda.CyclicLimit (Particle sheet determinant)
variable {h : ℕ} [NeZero h] {m s : ℝ} {a : ZMod h} {ξ : ℂ}
open Toda.Modal (plane modes nonsingular)
open Toda.FreeMode (H project assemble)
open Toda.CyclicLimit (first second kernel good finite)
open Toda.WeakDomain (State Graph)
open Toda.Weight (Aux)
open Toda.Gauss (column_action)

def emit (c : Particle h) : H →L[ℂ] plane h :=
  (ContinuousLinearMap.pi fun i => modes h i c.val • ContinuousLinearMap.id ℂ H).codRestrict
    (plane h) (by
      intro g
      change ∑ i, modes h i c.val • g = 0
      have e : ∑ i, modes h i c.val = 0 := Classical.wave_mem c.property
      rw [← Finset.sum_smul,e,zero_smul])

def readMode (c : Particle h) : plane h →L[ℂ] H := (project c).comp (plane h).subtypeL

theorem mode (b c : Particle h) (f : H) :
    readMode b (emit c f) = if b = c then f else 0 := by
  change ∑ i, (modes h)⁻¹ b.val i • (modes h i c.val • f) = _
  simp_rw [smul_smul]
  rw [← Finset.sum_smul,← Matrix.mul_apply,Matrix.nonsing_inv_mul _ (nonsingular h),
    Matrix.one_apply]
  by_cases e : b = c
  · subst c
    simp
  · simp [e,show b.val ≠ c.val from fun t => e (Subtype.ext t)]

def wave (m s : ℝ) (c : Particle h) (x : ℝ) :=
  Gauss.column (root (particleMass m c.val) s) x

def outgoing (m : ℝ) (a : ZMod h) (ξ : ℂ) (s : ℝ) (y : ℝ × Fin h) : plane h :=
  ∑ c : Particle h, emit c (first m a ξ y.1 c y.2 • wave m s c y.1)

def incoming (h : ℕ) [NeZero h] (m s : ℝ) (x : ℝ × Fin h) : plane h →L[ℂ] ℂ :=
  ∑ c : Particle h, second h x.1 x.2 c • (innerSL ℂ (wave m s c x.1)).comp (readMode c)

theorem incoming_apply (m s : ℝ) (x : ℝ × Fin h) (f : plane h) :
    incoming h m s x f =
      ∑ c : Particle h, second h x.1 x.2 c * inner ℂ (wave m s c x.1) (project c f.val) := by
  rw [incoming,sum_apply]
  rfl

theorem project_out (m : ℝ) (a : ZMod h) (ξ : ℂ) (s : ℝ) (c : Particle h) (y : ℝ × Fin h) :
    project c (outgoing m a ξ s y).val = first m a ξ y.1 c y.2 • wave m s c y.1 := by
  change readMode c (outgoing m a ξ s y) = _
  simp [outgoing,map_sum,mode]

omit [NeZero h] in
theorem dg (m : ℝ) (hs : 0 < s) (c : Particle h) (x y : ℝ) :
    HasDerivAt (fun z => Pais.green (Regular.rate m c.val z) x y)
      (inner ℂ (wave m s c x) (wave m s c y)) (-(s:ℂ)) := by
  obtain ⟨e,d⟩ := at_negative m c.val hs
  have r := root_pos (particleMass m c.val) hs
  have n := ofReal_ne_zero.mpr r.ne'
  have nz : 2 * Regular.rate m c.val (-(s:ℂ)) ≠ 0 := by rw [e]; exact mul_ne_zero two_ne_zero n
  rw [wave,wave,Gauss.pairing r]
  convert ((d.neg.mul_const (↑|x-y| : ℂ)).cexp.div (d.const_mul 2) nz) using 1
  · rfl
  simp only [Pi.neg_apply,e]
  field_simp
  ring

theorem derivative_kernel (m : ℝ) (a : ZMod h) (ξ : ℂ) (hs : 0 < s)
    (x y : ℝ × Fin h) : HasDerivAt (fun z => kernel m a ξ z x y)
      (incoming h m s x (outgoing m a ξ s y)) (-(s:ℂ)) := by
  simp_rw [kernel,Minor.entries,CyclicLimit.rates,incoming_apply,project_out,inner_smul_right]
  refine HasDerivAt.fun_sum fun c _ => ?_
  rw [mul_comm (first m a ξ y.1 c y.2),← mul_assoc]
  exact ((dg m hs c x.1 y.1).const_mul _).mul_const _

end Toda.Heat
