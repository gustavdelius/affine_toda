module

public import Mathlib.LinearAlgebra.Matrix.ConjTranspose
public import Mathlib.LinearAlgebra.Dual.Lemmas
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.LinearCombination

/-! The doublet reflection equations in the principal gradation (Part VII).
The two epsilon parameters in this file are indexed by coideal node. -/

@[expose] public section
namespace Toda.Boundary
open Matrix
variable {F : Type*} [Field F]

abbrev Two (F : Type*) := Matrix (Fin 2) (Fin 2) F

def two (a b c d : F) : Two F :=
  Matrix.of fun i j => if i = 0 then (if j = 0 then a else b) else (if j = 0 then c else d)

theorem product (X Y : Two F) (i j : Fin 2) :
    (X * Y) i j = X i 0 * Y 0 j + X i 1 * Y 1 j :=
  by rw [Matrix.mul_apply, Fin.sum_univ_two]

omit [Field F] in
theorem two_ext {X Y : Two F}
    (a : X 0 0 = Y 0 0) (b : X 0 1 = Y 0 1)
    (c : X 1 0 = Y 1 0) (d : X 1 1 = Y 1 1) : X = Y := by
  have cases₂ : ∀ i : Fin 2, i = 0 ∨ i = 1 := by decide
  ext i j
  rcases cases₂ i with rfl | rfl <;> rcases cases₂ j with rfl | rfl
  · exact a
  · exact b
  · exact c
  · exact d

def b₁ (q y c ε : F) := two (ε*q) y (q*c*y⁻¹) (ε*q⁻¹)
def b₀ (q y c ε : F) := two (ε*q⁻¹) (q*c*y⁻¹) y (ε*q)

def solves (q y c₀ c₁ ε₀ ε₁ : F) (X : Two F) : Prop :=
  X * b₁ q y c₁ ε₁ = b₁ q y⁻¹ c₁ ε₁ * X ∧
  X * b₀ q y c₀ ε₀ = b₀ q y⁻¹ c₀ ε₀ * X

def detFactor (y : F) := y^2 - (y⁻¹)^2
def entry (q y u v : F) := (q-q⁻¹) * (u*y + v*y⁻¹)

def reflection (q y ε₀ ε₁ : F) :=
  two (entry q y ε₁ ε₀) (detFactor y) (detFactor y) (entry q y ε₀ ε₁)

variable {q y : F}

theorem reflection_solves (hq : q ≠ 0) (ε₀ ε₁ t : F) (y : F) :
    solves q y q⁻¹ q⁻¹ ε₀ ε₁ (t • reflection q y ε₀ ε₁) := by
  constructor <;> apply two_ext <;>
    simp only [product] <;> simp [reflection, two, entry, detFactor, b₀, b₁, hq] <;> ring

theorem reflection_ne (hd : detFactor y ≠ 0) (q ε₀ ε₁ : F) :
    reflection q y ε₀ ε₁ ≠ 0 := fun h => hd (congrFun (congrFun h 0) 1)

/-- Exact solution of the eight linear equations on the regular locus. -/
theorem sg_k_unique (hq : q ≠ 0) (hy : y ≠ 0) (hd : detFactor y ≠ 0)
    (ε₀ ε₁ : F) (X : Two F) :
    solves q y q⁻¹ q⁻¹ ε₀ ε₁ X ↔ ∃ t : F, X = t • reflection q y ε₀ ε₁ := by
  constructor
  · rintro ⟨u,v⟩
    have a := congrFun (congrFun u 0) 1
    have b := congrFun (congrFun v 0) 1
    have c := congrFun (congrFun v 0) 0
    simp only [product] at a b c
    simp [b₀, b₁, two, hq] at a b c
    have hb : X 1 0 = X 0 1 := by
      apply mul_left_cancel₀ hy
      linear_combination -c
    have ha : X 0 0 * detFactor y = X 0 1 * entry q y ε₁ ε₀ := by
      unfold detFactor entry
      linear_combination y*a - y⁻¹*b
    have he : X 1 1 * detFactor y = X 0 1 * entry q y ε₀ ε₁ := by
      unfold detFactor entry
      linear_combination y⁻¹*a - y*b
    refine ⟨X 0 1 / detFactor y, ?_⟩
    apply two_ext <;> simp [reflection, two, hd, hb]
    · rw [div_mul_eq_mul_div, eq_div_iff hd]
      exact ha
    · rw [div_mul_eq_mul_div, eq_div_iff hd]
      exact he
  · rintro ⟨t, rfl⟩
    exact reflection_solves hq ε₀ ε₁ t y

/-- The boundary labels are crossed, ε₁ corresponds to C₀ and ε₀ to C₁.
The UV–IR dictionary itself is an input. -/
theorem crossed_labels (hq : q ≠ 0) (hy : y ≠ 0) (hd : detFactor y ≠ 0)
    (f : F → F) (C₀ C₁ : F) (X : Two F) :
    solves q y q⁻¹ q⁻¹ (f C₁) (f C₀) X ↔
    ∃ t : F, X = t • two (entry q y (f C₀) (f C₁)) (detFactor y) (detFactor y)
      (entry q y (f C₁) (f C₀)) :=
  sg_k_unique hq hy hd _ _ _

/-- General unshifted generators. The diagonal equations remove both
diagonal entries before any division by a boundary coefficient. -/
theorem unshifted_iff (hq : q ≠ 0) (hy : y ≠ 0) (hd : detFactor y ≠ 0)
    (c₀ c₁ : F) :
    (∃ X : Two F, X ≠ 0 ∧ solves q y c₀ c₁ 0 0 X) ↔ c₀*c₁ = (q⁻¹)^2 := by
  constructor
  · rintro ⟨X, hn, u, v⟩
    have a := congrFun (congrFun u 0) 1
    have b := congrFun (congrFun v 1) 0
    have c := congrFun (congrFun u 0) 0
    have d := congrFun (congrFun v 0) 0
    simp only [product] at a b c d
    simp [b₀, b₁, two] at a b c d
    have e : X 0 0 = 0 := by
      apply (mul_eq_zero.mp (show X 0 0 * detFactor y = 0 by
        unfold detFactor
        linear_combination y*a + y⁻¹*b)).resolve_right hd
    have f : X 1 1 = 0 := by
      apply (mul_eq_zero.mp (show X 1 1 * detFactor y = 0 by
        unfold detFactor
        linear_combination y⁻¹*a + y*b)).resolve_right hd
    have g : X 0 1 * (q*c₁) = X 1 0 := by
      apply mul_right_cancel₀ (inv_ne_zero hy)
      linear_combination c
    have l : X 0 1 = X 1 0 * (q*c₀) := by
      apply mul_right_cancel₀ hy
      linear_combination d
    have h : X 0 1 ≠ 0 := by
      intro hz
      apply hn
      rw [hz, zero_mul] at g
      exact two_ext e hz g.symm f
    have k : q^2 * (c₀*c₁) = 1 := by
      apply mul_left_cancel₀ h
      linear_combination q*c₀*g - l
    apply mul_left_cancel₀ (pow_ne_zero 2 hq)
    rw [k, inv_pow, mul_inv_cancel₀ (pow_ne_zero _ hq)]
  · intro h
    have k : q^2 * (c₀*c₁) = 1 := by rw [h, inv_pow, mul_inv_cancel₀ (pow_ne_zero _ hq)]
    refine ⟨two 0 1 (q*c₁) 0, ?_, ?_⟩
    · intro hz
      exact one_ne_zero (congrFun (congrFun hz 0) 1 : (1 : F) = 0)
    constructor <;> apply two_ext <;> simp only [product] <;> simp [two, b₁, b₀]
    all_goals first | ring1 | linear_combination -y*k | linear_combination y⁻¹*k

theorem exceptional_identity (q c₀ c₁ ε₀ ε₁ : F) :
    solves q 1 c₀ c₁ ε₀ ε₁ 1 := by simp [solves]

end Toda.Boundary
