module

public import TodaAnalysis.Modes
public import TodaAnalysis.Continuation

@[expose] public section
noncomputable section
namespace Toda.Hirota
open Toda.Theta Filter Topology
variable {N : Type*} [Fintype N] {h : ℕ}
variable (c : ZMod h → Finset N → ℂ) (a b : N → ℂ)

omit [Fintype N] in
theorem moved_zero : moved c a 0 = c := funext fun j => move_zero (c j) a

omit [Fintype N] in
theorem moved_comm (x y : ℝ) :
    moved (moved c a x) b y = moved (moved c b y) a x :=
  funext fun j => move_comm (c j) a b x y

theorem row_fun (r : Finset N → ℂ) (j : ZMod h) :
    (fun y => row (moved c a y) r j) = moment (c j) a r :=
  funext fun x => (moment_eq (c j) a r x).symm

theorem row_diff (r : Finset N → ℂ) (j : ZMod h) (x : ℝ) :
    HasDerivAt (fun y => row (moved c a y) r j)
      (row (moved c a x) (r * slopes a) j) x := by
  rw [row_fun, ← show moment (c j) a (r * slopes a) x =
    row (moved c a x) (r * slopes a) j from moment_eq _ _ _ _]
  exact moment_deriv _ _ _ _

def equation (m : ℂ) :=
  bilinear m (row c 1) (row c (slopes a)) (row c (slopes b))
    (row c (slopes a * slopes b))

theorem directional (m : ℂ) (e : ∀ x, equation (moved c a x) a b m) :
    linearized m (row c 1) (row c (slopes a)) (row c (slopes a * slopes a))
      (row c (slopes b)) (row c ((slopes a * slopes a) * slopes b)) := by
  let R := fun (r : Finset N → ℂ) (x : ℝ) => row (moved c a x) r
  have t := differentiate m (R 1) (R (slopes a)) (R (slopes b)) (R (slopes a * slopes b))
    (R (slopes a * slopes a) 0) (R ((slopes a * slopes a) * slopes b) 0) 0
    (fun j => by simpa only [one_mul, R] using row_diff c a 1 j 0)
    (fun j => row_diff c a _ j 0)
    (fun j => by simpa only [mul_comm (slopes b) (slopes a), R] using row_diff c a (slopes b) j 0)
    (fun j => by simpa only [mul_right_comm (slopes a) (slopes b) (slopes a), R] using row_diff c a (slopes a * slopes b) j 0) e
  simpa only [R, moved_zero] using t

theorem chiral [NeZero h] (m : ℂ) (hb : ∀ i, 0 < (b i).re) (hc : ∀ j, c j ∅ ≠ 0)
    (e : ∀ x y, equation (moved (moved c b x) a y) a b m) (reg : ∀ j, row c 1 j ≠ 0) :
    stress (row c 1) (row c (slopes a)) (row c (slopes a * slopes a)) = 0 := by
  let R := fun (r : Finset N → ℂ) (x : ℝ) => row (moved c b x) r
  have an (r : Finset N → ℂ) (j : ZMod h) (x : ℝ) :
      AnalyticAt ℝ (fun y => R r y j) x := by
    unfold R
    rw [row_fun]
    exact moment_analytic _ _ _ _
  have l (r : Finset N → ℂ) (j : ZMod h) :
      Tendsto (fun y => R r y j) atBot (𝓝 (c j ∅ * r ∅)) := by
    unfold R
    rw [row_fun]
    exact moment_limit _ _ _ hb
  have out := stress_zero (R 1) (R (slopes a)) (R (slopes a * slopes a)) (fun j => c j ∅)
    hc (an _) (an _) (an _) (fun j => by simpa using l 1 j)
    (fun j => by simpa [slopes] using l (slopes a) j)
    (fun j => by simpa [slopes] using l (slopes a * slopes a) j)
    (fun x hx => stress_deriv m _ _ _ (R (slopes b) x) (R (slopes a * slopes b) x)
      (R ((slopes a * slopes a) * slopes b) x) x
      (fun j => by simpa only [one_mul, R] using row_diff c b 1 j x)
      (fun j => row_diff c b _ j x) (fun j => row_diff c b _ j x) hx
      (by simpa only [moved_zero, equation, R] using e x 0)
      (directional _ _ _ m (e x))) 0 (by simpa only [R, moved_zero] using reg)
  simpa only [R, moved_zero] using out

end Toda.Hirota
