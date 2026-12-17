module

public import TodaMatrices.Boundary
public import Mathlib.Analysis.Complex.Trigonometric

/-! Defect–boundary fusion on a two-dimensional charge sector. The
meromorphic scalar relation eq-dbd-scalar-identity is an explicit input.
Set y=exp(λθ), d=exp(λθd), a=exp(iηD), l=q^(-n), h=q^(n+1+s). -/

@[expose] public section
noncomputable section
namespace Toda.Boundary
open Complex

def jump (w : ℂ) := two 1 (-I*w) (-I*w) 1
def diagonal (l h : ℂ) := two l 0 0 h
def dirichlet (y a : ℂ) := diagonal (y*a + y⁻¹*a⁻¹) (y*a⁻¹ + y⁻¹*a)

def ch (z : ℂ) := (z+z⁻¹)/2
def sh (z : ℂ) := (z-z⁻¹)/2

/-- P₀± and Q₀ in exponential coordinates. -/
def gz (y d a : ℂ) :=
  two (ch y * ch a * ch d + sh y * sh a * sh d) (I * sh y * ch y)
    (I * sh y * ch y) (ch y * ch a * ch d - sh y * sh a * sh d)

theorem jump_product (w : ℂ) : jump (-w) * jump w = (1+w^2) • (1 : Two ℂ) := by
  apply two_ext <;> simp only [product, Matrix.smul_apply] <;>
    simp [jump, two, smul_eq_mul] <;> ring_nf
  all_goals simp [I_sq]

theorem jump_inverse {w : ℂ} (hn : 1+w^2 ≠ 0) :
    ((1+w^2)⁻¹ • jump (-w)) * jump w = 1 := by
  rw [smul_mul_assoc, jump_product, inv_smul_smul₀ hn]

theorem diagonal_inverse {l h : ℂ} (hl : l ≠ 0) (hh : h ≠ 0) :
    diagonal l⁻¹ h⁻¹ * diagonal l h = 1 := by
  apply two_ext <;> simp only [product] <;> simp [diagonal, two, hl, hh]

set_option maxHeartbeats 4000000 in
theorem defect_middle {y d a : ℂ} (hy : y ≠ 0) (hd : d ≠ 0) (ha : a ≠ 0) :
    jump (-(y*d)⁻¹) * dirichlet y a * jump (y/d) =
      (4/d) • (diagonal 1 (-a)⁻¹ * gz y d a * diagonal 1 (-a)) := by
  apply two_ext <;> simp only [product, Matrix.smul_apply] <;>
    simp [jump, dirichlet, diagonal, gz, sh, ch, two, smul_eq_mul]
  all_goals
    field_simp
    ring_nf
  all_goals
    simp only [I_sq]
    ring

/-- The common factor R includes R₀ σ(η,u)/cos η, and p is the ratio of
the two defect factors. This also allows an offset-independent rescaling
of transmission since only the ratio enters. -/
theorem defect_fusion_k {y d a p σ : ℂ} (hy : y ≠ 0) (hd : d ≠ 0) (ha : a ≠ 0)
    (hc : ch d ≠ 0) (hσ : σ = (1+(d⁻¹)^2) / (1+((y*d)⁻¹)^2) * p) (R l h : ℂ) :
    (p * R / 2) • (diagonal l⁻¹ h⁻¹ *
      (((1 + ((y*d)⁻¹)^2)⁻¹ • jump (-(y*d)⁻¹)) * dirichlet y a * jump (y/d)) *
      diagonal l h) =
    (diagonal l⁻¹ h⁻¹ * diagonal 1 (-a)⁻¹) *
      ((R * σ / ch d) • gz y d a) * (diagonal 1 (-a) * diagonal l h) := by
  have coeff : p*R/2 * ((1+((y*d)⁻¹)^2)⁻¹ * (4/d)) = R*σ/ch d := by
    rw [eq_div_iff hc, hσ]
    have aux : 2/d * ch d = 1 + (d⁻¹)^2 := by
      unfold ch
      field_simp
    rw [← aux, div_eq_mul_inv (2/d * _)]
    ring
  rw [smul_mul_assoc, smul_mul_assoc, defect_middle hy hd ha]
  simp only [mul_smul_comm, smul_mul_assoc, smul_smul, mul_assoc, ← coeff]

end Toda.Boundary
