module

public import Mathlib.LinearAlgebra.Matrix.ConjTranspose
public import Mathlib.Analysis.Complex.Trigonometric
public import Mathlib.Tactic.Linarith

/-! The incoming and outgoing middle heights may index different spaces.
All identities are pointwise, so the positive diagonal metrics can vary
arbitrarily with the rapidities. -/
@[expose] public section
noncomputable section
open Matrix
open scoped ComplexConjugate
namespace Toda.RSOS

theorem forced_ratio {z w : ℂ} (hne : z ≠ 0) (hminus : conj z = -w)
    {x y : ℝ} (hy : 0 < y) (h : conj z * y = (x : ℂ) * w) :
    x / y = -1 := by
  have hw : w ≠ 0 := by
    intro e
    rw [e, neg_zero] at hminus
    exact hne (by simpa using congrArg (starRingEnd ℂ) hminus)
  rw [hminus, neg_mul, mul_comm w, ← neg_mul] at h
  have e : -y = x := by exact_mod_cast mul_right_cancel₀ hw h
  rw [← e, neg_div, div_self hy.ne']

theorem no_positive_adjoint {z w : ℂ} (hne : z ≠ 0) (hminus : conj z = -w)
    {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    conj z * y ≠ (x : ℂ) * w := by
  intro h
  have e := forced_ratio hne hminus hy h
  have ep := div_pos hx hy
  linarith

variable {U V W : Type*} [Fintype U] [Fintype V] [Fintype W]
    [DecidableEq U] [DecidableEq V] [DecidableEq W]

def unitaryMap (S : Matrix V U ℂ) : Prop := Sᴴ * S = 1 ∧ S * Sᴴ = 1

theorem unitary_of_braiding {S : Matrix V U ℂ} {R : Matrix U V ℂ}
    (ha : Sᴴ = R) (h₁ : R * S = 1) (h₂ : S * R = 1) : unitaryMap S := by
  unfold unitaryMap
  rw [ha]
  exact ⟨h₁, h₂⟩

theorem compose_unitary {S : Matrix V U ℂ} {T : Matrix W V ℂ}
    (hS : unitaryMap S) (hT : unitaryMap T) : unitaryMap (T * S) := by
  unfold unitaryMap
  rw [conjTranspose_mul]
  constructor
  · rw [← Matrix.mul_assoc, Matrix.mul_assoc Sᴴ, hT.1, Matrix.mul_one, hS.1]
  · rw [← Matrix.mul_assoc, Matrix.mul_assoc T, hS.2, Matrix.mul_one, hT.2]

theorem transfer_unitary (L : List (Matrix U U ℂ)) (h : ∀ S ∈ L, unitaryMap S) :
    unitaryMap L.prod := by
  induction L with
  | nil => simp [unitaryMap]
  | cons S L ih =>
    rw [List.prod_cons]
    exact compose_unitary (ih (fun M hM => h M (List.mem_cons_of_mem _ hM)))
      (h S (List.mem_cons_self ..))

/-- The equation S† D_out S = D_in and the reverse scattering matrix force
a positive weighted adjoint relation entry by entry. -/
theorem metric_obstruction {S : Matrix V U ℂ} {R : Matrix U V ℂ}
    (hSR : S * R = 1) (b : U) (d : V)
    (hne : S d b ≠ 0) (hminus : conj (S d b) = -R b d)
    (x : U → ℝ) (y : V → ℝ) (hx : ∀ i, 0 < x i) (hy : ∀ j, 0 < y j) :
    Sᴴ * diagonal (fun j => (y j : ℂ)) * S ≠ diagonal (fun i => (x i : ℂ)) := by
  intro h
  have e := congrArg (fun M : Matrix U U ℂ => M * R) h
  rw [Matrix.mul_assoc, hSR, Matrix.mul_one] at e
  have f := congrArg (fun M : Matrix U V ℂ => M b d) e
  rw [Matrix.mul_diagonal, Matrix.diagonal_mul] at f
  exact no_positive_adjoint hne hminus (hx b) (hy d) f

end Toda.RSOS
