module

public import Mathlib.LinearAlgebra.Matrix.Charpoly.Eigs
public import Mathlib.Analysis.Complex.Trigonometric
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring

/-! Type I₋, h = 3. The sector phases aᵢ are q raised to (Q+s)ᵢ.
The charge in the incoming defect state is Q+eᵢ for the barred block,
Q−eᵢ for the vector block. -/
@[expose] public section
noncomputable section
namespace Toda.Transmit

abbrev Site := Fin 3
abbrev Phase := Site → ℂ
abbrev Entry := ℂ → Phase → Site → Site → ℂ

/-- Each amplitude takes the phases of the incoming defect, then the incoming
and outgoing soliton indices. For the vector j = i−1 is the converting entry. -/
def vector : Entry := fun X n i j =>
  if i = j then (n i)⁻¹ else if i = j + 1 then X else 0

/-- For j = i+2 the three consecutive phases multiply to one by neutrality. -/
def anti : Entry := fun X n i j =>
  if i = j then n i else if j = i + 1 then X * n i * n j else X^2

def incoming (a : Phase) (t : ℂ) (i k : Site) := if k = i then t * a k else a k

def block (m : Entry) (X : ℂ) (a : Phase) (t : ℂ) : Matrix Site Site ℂ :=
  Matrix.of fun j i => m X (incoming a t i) i j

/-- Exchange soliton indices only. In particular the defect phases still
depend on the column, not on the exchanged soliton index. -/
def crossed (m : Entry) (X : ℂ) (a : Phase) (t : ℂ) : Matrix Site Site ℂ :=
  Matrix.of fun j i => m X (incoming a t i) j i

def cI (q X : ℂ) := 1 + q^2 * X^3
def cII (q X : ℂ) := 1 - q * X^3

variable {a : Phase} {q X : ℂ}

private theorem third (ha : ∀ i, a i ≠ 0) {t : ℂ} (hp : a 0 * a 1 * a 2 = t) :
    a 2 = t / (a 0 * a 1) := by
  rw [eq_div_iff (mul_ne_zero (ha 0) (ha 1)), mul_comm, hp]

private theorem sites : ∀ i : Fin 3, i = 0 ∨ i = 1 ∨ i = 2 := by decide

set_option maxHeartbeats 1000000 in
theorem crossing_I_product (hq : q ≠ 0) (ha : ∀ i, a i ≠ 0)
    (hp : a 0 * a 1 * a 2 = q⁻¹) (X : ℂ) :
    block anti (-q*X) a q * crossed vector X a q = cI q X • (1 : Matrix Site Site ℂ) := by
  have ha₀ := ha 0
  have ha₁ := ha 1
  apply Matrix.ext
  intro i j
  rcases sites i with rfl | rfl | rfl <;> rcases sites j with rfl | rfl | rfl <;>
    simp [Matrix.mul_apply, Fin.sum_univ_three, block, crossed, vector, anti, incoming, cI,
      third ha hp]
  all_goals field_simp
  all_goals ring

set_option maxHeartbeats 1000000 in
theorem crossing_II_product (hq : q ≠ 0) (ha : ∀ i, a i ≠ 0)
    (hp : a 0 * a 1 * a 2 = q) (X : ℂ) :
    block vector (-q*X) a q⁻¹ * crossed anti X a q⁻¹ = cII q X • (1 : Matrix Site Site ℂ) := by
  have ha₀ := ha 0
  have ha₁ := ha 1
  apply Matrix.ext
  intro i j
  rcases sites i with rfl | rfl | rfl <;> rcases sites j with rfl | rfl | rfl <;>
    simp [Matrix.mul_apply, Fin.sum_univ_three, block, crossed, vector, anti, incoming, cII,
      third ha hp]
  all_goals field_simp
  all_goals ring

private theorem scaled_inverse {A B : Matrix Site Site ℂ} {c : ℂ}
    (h : A * B = c • (1 : Matrix Site Site ℂ)) (hc : c ≠ 0) : B = c • A⁻¹ := by
  have e : A * (c⁻¹ • B) = 1 := by
    rw [Matrix.mul_smul, h, inv_smul_smul₀ hc]
  rw [Matrix.inv_eq_right_inv e, smul_inv_smul₀ hc]

theorem crossing_I (hq : q ≠ 0) (ha : ∀ i, a i ≠ 0) (hp : a 0 * a 1 * a 2 = q⁻¹)
    (h : cI q X ≠ 0) :
    crossed vector X a q = cI q X • (block anti (-q*X) a q)⁻¹ :=
  scaled_inverse (crossing_I_product hq ha hp X) h

theorem crossing_II (hq : q ≠ 0) (ha : ∀ i, a i ≠ 0) (hp : a 0 * a 1 * a 2 = q)
    (h : cII q X ≠ 0) :
    crossed anti X a q⁻¹ = cII q X • (block vector (-q*X) a q⁻¹)⁻¹ :=
  scaled_inverse (crossing_II_product hq ha hp X) h

end Toda.Transmit
