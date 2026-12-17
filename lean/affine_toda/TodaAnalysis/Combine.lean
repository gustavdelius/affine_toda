module

public import TodaAnalysis.Characteristic
public import TodaAnalysis.StressDensity
public import TodaAnalysis.JetsData

/-! The two characteristic directions give both canonical densities.
The input is the bilinear equation everywhere, with no regularity
requirement off the time slice. -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
open Toda.Theta
variable {N : Type*} [Fintype N] {h : ℕ}

private theorem rows (c : ZMod h → Finset N → ℂ) (r s : Finset N → ℂ) :
    row c (r+s) = row c r + row c s ∧ row c (r-s) = row c r - row c s := by
  constructor <;> funext j <;>
    simp only [row, Pi.add_apply, Pi.sub_apply, mul_add, mul_sub, Finset.sum_add_distrib,
      Finset.sum_sub_distrib]

variable (c : ZMod h → Finset N → ℂ) (p q : N → ℂ) (m : ℂ)

omit [Fintype N] in
private theorem rates :
    slopes (p+q) = slopes p + slopes q ∧ slopes (p-q) = slopes p - slopes q := by
  constructor <;> funext s <;>
    simp only [slopes, Pi.add_apply, Pi.sub_apply, Finset.sum_add_distrib, Finset.sum_sub_distrib]

theorem equation_iff :
    equation c (p+q) (p-q) m ↔
    bilinear m (row c 1) (row c (slopes p) + row c (slopes q))
      (row c (slopes p) - row c (slopes q))
      (row c (slopes p * slopes p) - row c (slopes q * slopes q)) := by
  rw [equation, (rates p q).1, (rates p q).2,
    show (slopes p + slopes q)*(slopes p - slopes q) =
      slopes p * slopes p - slopes q * slopes q by ring,
    (rows c _ _).1, (rows c _ _).2, (rows c _ _).2]

theorem densities [NeZero h] (hp : ∀ i, 0 < ((p+q) i).re) (hm : ∀ i, 0 < ((p-q) i).re)
    (hc : ∀ j, c j ∅ ≠ 0)
    (e : ∀ x t, equation (moved (moved c p x) q t) (p+q) (p-q) m)
    (x : ℝ) (reg : ∀ j, row (moved c p x) 1 j ≠ 0) :
    let r := row (moved c p x)
    let P := slopes p
    let Q := slopes q
    scaledEnergy m (r 1) (r P) (r Q) = 2 * ∑ j, hessian (r 1) (r P) (r P) (r (P*P)) j ∧
    scaledMomentum (r 1) (r P) (r Q) = 2 * ∑ j, hessian (r 1) (r P) (r Q) (r (P*Q)) j := by
  intro r P Q
  have hc' (j : ZMod h) : moved c p x j ∅ ≠ 0 := by simp [moved, move, slopes, hc]
  have two (y z : ℝ) :
      equation (moved (moved (moved c p x) (p-q) y) (p+q) z) (p+q) (p-q) m := by
    rw [translate]
    exact e _ _
  have rev (y z : ℝ) :
      equation (moved (moved (moved c p x) (p+q) y) (p-q) z) (p-q) (p+q) m := by
    rw [moved_comm (moved c p x)]
    intro j
    rw [mul_comm (slopes (p-q)), mul_comm (row _ (slopes (p-q)) j)]
    exact two z y j
  have s := chiral _ _ _ m hm hc' two reg
  have d := chiral _ _ _ m hp hc' rev reg
  have l := (equation_iff (moved c p x) p q m).mp (by simpa only [moved_zero] using e x 0)
  rw [(rates p q).1, show (slopes p + slopes q)*(slopes p + slopes q) =
    P*P+P*Q+P*Q+Q*Q by unfold P Q; ring, (rows _ _ _).1, (rows _ _ _).1,
    (rows _ _ _).1, (rows _ _ _).1] at s
  rw [(rates p q).2, show (slopes p - slopes q)*(slopes p - slopes q) =
    P*P-P*Q-P*Q+Q*Q by unfold P Q; ring, (rows _ _ _).1, (rows _ _ _).2,
    (rows _ _ _).2, (rows _ _ _).2] at d
  exact recombine m (r 1) (r P) (r Q) (r (P*P)) (r (P*Q)) (r (Q*Q)) reg s d l

end Toda.Hirota
