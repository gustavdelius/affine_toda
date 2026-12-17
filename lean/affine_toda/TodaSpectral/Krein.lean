module

public import Mathlib.Analysis.Complex.Basic
public import Mathlib.LinearAlgebra.Matrix.Charpoly.Eigs
public import Mathlib.Algebra.Polynomial.Roots
public import Mathlib.Analysis.Normed.Algebra.MatrixExponential

/-! The four claims of prp-krein-spectrum in arbitrary finite dimension.
Coordinates are taken in an orthonormal basis for the positive inner product.
No commuting antilinear map is assumed. -/
@[expose] public section
noncomputable section
open Matrix NormedSpace
open scoped Matrix ComplexConjugate
namespace Toda.Krein

variable {n : Type*} [Fintype n]

def form (J : Matrix n n ℂ) (x y : n → ℂ) : ℂ := star x ⬝ᵥ (J *ᵥ y)

variable [DecidableEq n]

structure System (J H : Matrix n n ℂ) : Prop where
  hermitian : J.IsHermitian
  square : J * J = 1
  adjoint : Hᴴ = J * H * J

variable {J H : Matrix n n ℂ}

/-- Coefficient conjugation fixes the characteristic polynomial, even for
non-diagonalizable H. -/
theorem real_charpoly (p : System J H) :
    H.charpoly.map (starRingEnd ℂ) = H.charpoly := by
  have e := Matrix.charpoly_map Hᵀ (starRingEnd ℂ)
  rw [Matrix.charpoly_transpose] at e
  change Hᴴ.charpoly = H.charpoly.map (starRingEnd ℂ) at e
  rw [← e, p.adjoint, Matrix.charpoly_mul_comm, ← mul_assoc, p.square, one_mul]

theorem multiplicity (p : System J H) (z : ℂ) :
    H.charpoly.rootMultiplicity z = H.charpoly.rootMultiplicity (conj z) := by
  have e := Polynomial.eq_rootMultiplicity_map (p := H.charpoly)
    (starRingEnd ℂ).injective z
  rw [real_charpoly p] at e
  exact e

theorem conjugate_spectrum (p : System J H) (z : ℂ) :
    z ∈ spectrum ℂ H ↔ conj z ∈ spectrum ℂ H := by
  rw [Matrix.mem_spectrum_iff_isRoot_charpoly, Matrix.mem_spectrum_iff_isRoot_charpoly,
    ← Polynomial.rootMultiplicity_pos H.charpoly_monic.ne_zero,
    ← Polynomial.rootMultiplicity_pos H.charpoly_monic.ne_zero, multiplicity p z]

/-- The matrix version of Part IX's transfer identity. -/
theorem krein_form (p : System J H) (x y : n → ℂ) :
    form J (H *ᵥ x) y = form J x (H *ᵥ y) := by
  have h : Hᴴ * J = J * H := by rw [p.adjoint, mul_assoc, p.square, mul_one]
  rw [form, form, star_mulVec, ← dotProduct_mulVec, mulVec_mulVec, h, mulVec_mulVec]

theorem pairing (p : System J H) {x y : n → ℂ} {z w : ℂ}
    (hx : H *ᵥ x = z • x) (hy : H *ᵥ y = w • y) :
    (conj z - w) * form J x y = 0 := by
  have h := krein_form p x y
  rw [hx, hy, form, form, star_smul, smul_dotProduct, mulVec_smul, dotProduct_smul] at h
  rw [sub_mul, sub_eq_zero]
  exact h

theorem orthogonal (p : System J H) {x y : n → ℂ} {z w : ℂ}
    (hx : H *ᵥ x = z • x) (hy : H *ᵥ y = w • y) (hne : z ≠ conj w) :
    form J x y = 0 := by
  have hm : conj z ≠ w := by
    intro h
    apply hne
    rw [← h, starRingEnd_self_apply]
  exact (mul_eq_zero.mp (pairing p hx hy)).resolve_left (sub_ne_zero.mpr hm)

theorem neutral (p : System J H) {x : n → ℂ} {z : ℂ}
    (hx : H *ᵥ x = z • x) (hn : z.im ≠ 0) : form J x x = 0 :=
  orthogonal p hx hx (fun h => hn (Complex.conj_eq_iff_im.mp h.symm))

def evolution (H : Matrix n n ℂ) (t : ℝ) := exp ((-Complex.I * (t : ℂ)) • H)

theorem evolution_adjoint (p : System J H) (t : ℝ) :
    (evolution H t)ᴴ = J * exp (-((-Complex.I * (t : ℂ)) • H)) * J := by
  have e : star (-Complex.I * (t : ℂ)) = -(-Complex.I * (t : ℂ)) := by
    simp
  rw [evolution, ← Matrix.exp_conjTranspose, conjTranspose_smul, e, p.adjoint,
    ← Matrix.smul_mul, ← Matrix.mul_smul, neg_smul]
  let u : (Matrix n n ℂ)ˣ := ⟨J, J, p.square, p.square⟩
  exact Matrix.exp_units_conj u (-((-Complex.I * (t : ℂ)) • H))

theorem krein_unitary (p : System J H) (t : ℝ) :
    (evolution H t)ᴴ * J * evolution H t = J := by
  rw [evolution_adjoint p, mul_assoc (J * _) J J, p.square, mul_one, mul_assoc, evolution]
  let A := (-Complex.I * (t : ℂ)) • H
  rw [← Matrix.exp_add_of_commute (-A) A (Commute.refl A).neg_left, neg_add_cancel,
    NormedSpace.exp_zero, mul_one]

theorem evolution_preserves (p : System J H) (t : ℝ) (x y : n → ℂ) :
    form J (evolution H t *ᵥ x) (evolution H t *ᵥ y) = form J x y := by
  rw [form, form, star_mulVec, ← dotProduct_mulVec, mulVec_mulVec, mulVec_mulVec,
    krein_unitary p t]

end Toda.Krein
