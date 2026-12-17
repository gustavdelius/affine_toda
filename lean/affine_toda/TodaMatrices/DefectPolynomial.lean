module

public import TodaMatrices.DefectInverse
public import Mathlib.Tactic.LinearCombination

/-! The positive-type gauge on the actual finite sum. The symbols a and b
denote logarithmic derivatives of the two diagonal factors A and B. -/
@[expose] public section
noncomputable section
namespace Toda.Defect
variable {h : ℕ}

def dm (σ l : ℂ) (A B a b w : Col h) (i : ZMod h) :=
  a i*M σ l (fun j => A j*B j) (fun j => A j*B (j+1)) w i +
    M σ l (fun j => A j*B j) (fun j => A j*B (j+1)) (b*w) i

def dn (A B a b : Col h) (ζ : ℂ) (w : Col h) (i : ZMod h) :=
  -(b i*poly A B ζ w i) - poly A B ζ (a*w) i

theorem differential_M (σ l : ℂ) (A B a b p q w : Col h) (i : ZMod h)
    (e : ∀ j, a j+b j = p j-q j) (f : ∀ j, a j+b (j+1) = q j-p (j+1)) :
    let u := fun j => A j*B j
    let v := fun j => A j*B (j+1)
    dm σ l A B a b w i = M σ l (du u p q) (dv v p q) w i := by
  simp only [dm, M, du, dv, Pi.mul_apply, ← e, ← f]
  ring

private theorem M_sub (σ l : ℂ) (u v x y : Col h) :
    M σ l u v (x-y) = M σ l u v x - M σ l u v y := by
  funext i
  simp only [M, Pi.sub_apply]
  ring

private theorem M_neg (σ l : ℂ) (u v x : Col h) :
    M σ l u v (-x) = -M σ l u v x := by
  funext i
  simp only [M, Pi.neg_apply]
  ring

theorem poly_gauge (σ l : ℂ) (A B a b : Col h)
    (ha : ∀ j, A j ≠ 0) (hb : ∀ j, B j ≠ 0) (hc : 1-(l/σ)^h ≠ 0)
    (X Y : Col h → Col h) (hy : ∀ (c : ℂ) w, Y (c • w) = c • Y w)
    (gauge : ∀ w, dm σ l A B a b w =
      M σ l (fun j => A j*B j) (fun j => A j*B (j+1)) (X w) -
        Y (M σ l (fun j => A j*B j) (fun j => A j*B (j+1)) w))
    (w : Col h) :
    dn A B a b (l/σ) w = poly A B (l/σ) (Y w) - X (poly A B (l/σ) w) := by
  let u := fun j => A j*B j
  let v := fun j => A j*B (j+1)
  let c := 1-(l/σ)^h
  let N := poly A B (l/σ)
  have r (z : Col h) : M σ l u v (N z) = c • z := funext (inverse_right A B ha hb σ l z)
  have mi : Function.Injective (M σ l u v) := by
    intro x y he
    funext i
    apply mul_left_cancel₀ hc
    rw [← inverse_left A B ha hb σ l x i, ← inverse_left A B ha hb σ l y i]
    exact congrArg (fun t => N t i) he
  apply mi
  change M σ l u v (-(b*N w) - N (a*w)) = M σ l u v (N (Y w) - X (N w))
  rw [M_sub, M_sub, M_neg, r, r]
  have e : a*M σ l u v (N w) + M σ l u v (b*N w) =
      M σ l u v (X (N w)) - Y (M σ l u v (N w)) := gauge (N w)
  rw [r, hy] at e
  funext i
  have e' := congrFun e i
  simp only [Pi.add_apply, Pi.sub_apply, Pi.mul_apply, Pi.neg_apply, Pi.smul_apply,
    smul_eq_mul] at e' ⊢
  linear_combination -e'

/-- Extend to all nonzero spectral parameters, including the zeros of the
scale factor. The entrywise continuity assumption is automatic for Laurent
polynomials on this domain. Here ζ = λ/σ. -/
theorem poly_all (hh : h ≠ 0) {σ ζ : ℂ} (hs : σ ≠ 0) (hz : ζ ≠ 0)
    (A B a b : Col h) (ha : ∀ j, A j ≠ 0) (hb : ∀ j, B j ≠ 0)
    (X Y : ℂ → Col h → Col h) (hy : ∀ z (c : ℂ) w, Y z (c • w) = c • Y z w)
    (gauge : ∀ z : ℂ, z ≠ 0 → ∀ w, dm σ (z*σ) A B a b w =
      M σ (z*σ) (fun j => A j*B j) (fun j => A j*B (j+1)) (X z w) -
        Y z (M σ (z*σ) (fun j => A j*B j) (fun j => A j*B (j+1)) w))
    (w : Col h) (cont : ∀ i, ContinuousAt (fun z => dn A B a b z w i -
      (poly A B z (Y z w) i - X z (poly A B z w) i)) ζ) :
    dn A B a b ζ w = poly A B ζ (Y ζ w) - X ζ (poly A B ζ w) := by
  funext i
  apply sub_eq_zero.mp
  apply extend_spectral h hh hz _ (cont i)
  intro z h₀ hc
  have e := poly_gauge σ (z*σ) A B a b ha hb (by rwa [mul_div_cancel_right₀ _ hs])
    (X z) (Y z) (hy z) (gauge z h₀) w
  rw [mul_div_cancel_right₀ _ hs] at e
  exact sub_eq_zero.mpr (congrFun e i)

end Toda.Defect
