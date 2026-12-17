module

public import TodaProof.WeakRoots
public import TodaFluctuation.Special

/-! The free scalar equation has no whole-line square-integrable
eigenfunctions at any complex energy, including zero. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Complex Filter Topology
open MeasureTheory Toda.Control
variable {u v : ℝ → ℂ} {k z : ℂ}

theorem nonpositive (a : MemLp u 2 volume)
    (d : ∀ x, HasDerivAt u (k * u x) x) (hk : k.re ≤ 0) : u = 0 := by
  have v : Tendsto u atBot (𝓝 0) :=
    vanish (a := 0) d (a.restrict _) ((a.const_mul k).restrict _)
  funext x
  have b := forward (M := 0) (d := 1) (b := x) le_rfl zero_lt_one
    (fun y _ => (d y).differentiableAt)
    (fun y _ => by rw [(d y).deriv,sub_self,norm_zero,zero_mul]) hk v x le_rfl
  rw [zero_div,zero_mul] at b
  exact norm_le_zero_iff.mp b

theorem first_order (a : MemLp u 2 volume)
    (d : ∀ x, HasDerivAt u (k * u x) x) : u = 0 := by
  rcases le_total k.re 0 with h|h
  · exact nonpositive a d h
  have l : MemLp (fun x => u (-x)) 2 volume :=
    a.comp_measurePreserving (Measure.measurePreserving_neg (volume : Measure ℝ))
  have r (x : ℝ) : HasDerivAt (fun x => u (-x)) (-k * u (-x)) x := by
    simpa [Function.comp_def] using (d (-x)).scomp x (hasDerivAt_id' x).neg
  have q := nonpositive l r (by rw [neg_re]; exact neg_nonpos.mpr h)
  funext x
  simpa using congrFun q (-x)

theorem free_scalar (a : MemLp u 2 volume) (b : MemLp v 2 volume)
    (d : ∀ x, HasDerivAt u (v x) x) (e : ∀ x, HasDerivAt v (-z * u x) x) :
    u = 0 := by
  let t := Folded.kappa 0 z
  have t2 : t^2 = -z := by
    have q := Pair.kappa_square 0 z
    change (0:ℂ)^2 - t^2 = z at q
    linear_combination -q
  have f : MemLp (fun x => v x - t * u x) 2 volume := b.sub (a.const_mul t)
  have g (x : ℝ) : HasDerivAt (fun x => v x - t * u x) (-t * (v x - t * u x)) x := by
    refine ((e x).fun_sub ((d x).const_mul t)).congr_deriv ?_
    rw [← t2]
    ring
  have y := first_order f g
  apply first_order (k := t) a
  intro x
  have p : v x = t * u x := sub_eq_zero.mp (congrFun y x)
  rw [← p]
  exact d x

end Toda.Physical
