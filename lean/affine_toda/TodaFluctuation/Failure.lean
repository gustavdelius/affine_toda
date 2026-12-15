module

public import TodaFluctuation.CyclicSigns
public import TodaFluctuation.FoldChannel
public import TodaAnalysis.HalfLines

/-! Explicit obstructions to hypothesis R in the earlier half-line formulation. -/
@[expose] public section
noncomputable section
namespace Toda.Obstruction
open Toda.Classical Toda.Domain Toda.Folded

theorem cyclic {h : ℕ} [NeZero h] {m : ℝ} {a b j : ZMod h} {ξ z : ℂ}
    (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hab : b ≠ a)
    (hk : 0 < Real.cos (angle a - angle b)) (reg : ∀ i x, Toda.Classical.tau a i m 0 ξ x 0 ≠ 0)
    (bad : Cyclic.signTest a b ≤ 0) {q : ℝ → Taylor} {p : ℕ} (hp : 0 < p)
    (d : Tails z p q) (e : ∀ x, d.u x z = Cyclic.field m a b ξ j x) : False := by
  have f : (fun x => (q x).coeff 0) = Cyclic.field m a b ξ j :=
    funext fun x => ((d.expansion x).coeff_zero 1).trans (e x)
  have l := square_integrable d hp
  rw [f] at l
  exact bad.not_gt ((Cyclic.bound_iff m a b ξ j hm ha hb hab hk reg).mp l)

theorem folded {n a : ℕ} [NeZero (2*n)] {μ : ℝ} {ξ M : ℂ}
    (ha : 0 < a) (h : a < n) (hm : 0 < μ) {q : ℝ → Taylor}
    (d : Tails (M^2-(μ:ℂ)^2) 2 q)
    (e : ∀ x, d.u x = Toda.Folded.incident a ξ M μ (1 : ZMod (2*n)) x) : False := by
  have f : (fun x => (q x).coeff 1) = modeTangent a ξ μ (1 : ZMod (2*n)) := by
    funext x
    have r := (d.expansion x).hasDerivAt
    rw [e] at r
    exact r.unique (incident_deriv hm a ξ M _ x)
  have l := square_integrable d (show 1 < 2 by decide)
  rw [f] at l
  exact nonzero_limit (modeTangent_right hm (D_ne ha h ξ) _) (modeTail_ne ha h hm ξ) l

end Toda.Obstruction
