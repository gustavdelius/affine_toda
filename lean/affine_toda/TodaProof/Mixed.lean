module

public import Mathlib.Algebra.DualNumber
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.LinearAlgebra.Matrix.SchurComplement
public import Mathlib.Tactic.Ring

/-! Mixed first derivatives in two directions, encoded by dual numbers
over dual numbers. The mixed coefficient has no factorial. -/
@[expose] public section
noncomputable section
namespace Toda.Mixed
open Matrix TrivSqZeroExt

abbrev D := DualNumber (DualNumber ℂ)
def J (a b c d : ℂ) : D := ((a,b),(c,d))
def embed : ℂ →+* D :=
  (inlHom (DualNumber ℂ) (DualNumber ℂ)).comp (inlHom ℂ ℂ)

theorem embed_eq (a : ℂ) : embed a = J a 0 0 0 := rfl

theorem eq_iff (a b c d e f g h : ℂ) :
    J a b c d = J e f g h ↔ a = e ∧ b = f ∧ c = g ∧ d = h := by
  change (((a,b),(c,d)) : (ℂ × ℂ) × (ℂ × ℂ)) = ((e,f),(g,h)) ↔ _
  simp only [Prod.mk.injEq, and_assoc]

theorem plus (a b c d e f g h : ℂ) :
    J a b c d + J e f g h = J (a+e) (b+f) (c+g) (d+h) := rfl

theorem minus (a b c d e f g h : ℂ) :
    J a b c d - J e f g h = J (a-e) (b-f) (c-g) (d-h) := rfl

theorem times (a b c d e f g h : ℂ) :
    J a b c d * J e f g h =
      J (a*e) (a*f+b*e) (a*g+c*e) (a*h+b*g+(c*f+d*e)) := rfl

theorem one_eq : (1 : D) = J 1 0 0 0 := rfl

def motion (p q : ℂ) := J 1 p q (p*q)

theorem motion_add (p q r s : ℂ) : motion p q * motion r s = motion (p+r) (q+s) := by
  rw [motion, motion, motion, times, eq_iff]
  refine ⟨?_,?_,?_,?_⟩ <;> ring

theorem motion_prod {N : Type*} (s : Finset N) (p q : N → ℂ) :
    ∏ i ∈ s, motion (p i) (q i) = motion (∑ i ∈ s, p i) (∑ i ∈ s, q i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [motion, one_eq]
  | @insert i s hi ih => rw [Finset.prod_insert hi, ih, motion_add,
      Finset.sum_insert hi, Finset.sum_insert hi]

theorem jet_sum {N : Type*} (s : Finset N) (a b c d : N → ℂ) :
    ∑ i ∈ s, J (a i) (b i) (c i) (d i) =
      J (∑ i ∈ s, a i) (∑ i ∈ s, b i) (∑ i ∈ s, c i) (∑ i ∈ s, d i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp only [Finset.sum_empty]; rfl
  | @insert i s hi ih => simp only [Finset.sum_insert hi, ih, plus]

end Toda.Mixed
