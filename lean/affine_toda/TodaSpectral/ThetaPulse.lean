module

public import TodaSpectral.Theta

/-! One-soliton density calculation in tau coordinates.
Write Zⱼ for τⱼ − 1, p and −q for its spatial and temporal rates. -/
@[expose] public section
noncomputable section
namespace Toda.Theta
open Complex Toda.Classical ZMod AddChar

variable {h : ℕ} [NeZero h]
abbrev Row (h : ℕ) := ZMod h → ℂ

def w (z : ℂ) := z / (1+z)
def dw (z : ℂ) := z / (1+z)^2

private theorem pair_square {ζ z : ℂ} (a : 1+z ≠ 0) (b : 1+ζ*z ≠ 0) :
    (ζ-1)*((w (ζ*z)-w z)^2 + dw z + dw (ζ*z)) =
      (ζ+1)*(w (ζ*z)-w z) := by
  unfold w dw
  field_simp
  ring

/-- The square uses a bilinear form without conjugation. -/
def gradSq (Z : Row h) := ∑ j, (w (Z (j+1))-w (Z j))^2

theorem cyclic_square (Z : Row h) (ζ : ℂ) (hne : ζ ≠ 1)
    (step : ∀ j, Z (j+1) = ζ * Z j) (reg : ∀ j, 1+Z j ≠ 0) :
    gradSq Z = -2 * ∑ j, dw (Z j) := by
  have e (j : ZMod h) :
      (ζ-1)*((w (Z (j+1))-w (Z j))^2 + dw (Z j) + dw (Z (j+1))) =
      (ζ+1)*(w (Z (j+1))-w (Z j)) := by
    rw [step]
    exact pair_square (reg j) (by rw [← step]; exact reg _)
  have t := Finset.sum_congr (s₁ := Finset.univ) rfl (fun j _ => e j)
  have shift (f : ℂ → ℂ) : ∑ j, f (Z (j+1)) = ∑ j, f (Z j) :=
    Equiv.sum_comp (Equiv.addRight 1) (fun j => f (Z j))
  rw [← Finset.mul_sum, ← Finset.mul_sum, Finset.sum_add_distrib,
    Finset.sum_add_distrib, Finset.sum_sub_distrib, shift w, shift dw, sub_self, mul_zero] at t
  have t' := (mul_eq_zero.mp t).resolve_left (sub_ne_zero.mpr hne)
  unfold gradSq
  linear_combination t'

def potentialSum (Z : Row h) :=
  ∑ j, (1 - (1+Z (j-1)) * (1+Z (j+1)) / (1+Z j)^2)

theorem cyclic_potential (Z : Row h) (ζ : ℂ) (hz : ζ ≠ 0)
    (step : ∀ j, Z (j+1) = ζ * Z j) (reg : ∀ j, 1+Z j ≠ 0) :
    potentialSum Z = (2-ζ-ζ⁻¹) * ∑ j, dw (Z j) := by
  rw [potentialSum, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  have v : Z (j-1) = ζ⁻¹ * Z j := by
    have hy := step (j-1)
    rw [sub_add_cancel] at hy
    rw [hy, inv_mul_cancel_left₀ hz]
  rw [step, v, dw]
  field_simp [reg j]
  ring

/-- β² times the canonical densities, using ψ=iβφ and
ψⱼ=log τⱼ₋₁ − log τⱼ. The mass shell is p²−q²=mₐ². -/
def scaledEnergy (Z : Row h) (m p q : ℂ) :=
  -(p^2+q^2)/2 * gradSq Z + m^2 * potentialSum Z

def scaledMomentum (Z : Row h) (p q : ℂ) := -(p*q)*gradSq Z

theorem pulse_densities {a : ZMod h} (ha : a ≠ 0) (m : ℝ) (θ : ℂ) (E : ℂ)
    (reg : ∀ j, 1+wave a j*E ≠ 0) :
    let Z := fun j => wave a j * E
    let p := (particleMass m a:ℂ)*cosh θ
    let q := (particleMass m a:ℂ)*sinh θ
    scaledEnergy Z m p q = 2*p^2 * ∑ j, dw (Z j) ∧
    scaledMomentum Z p q = 2*p*q * ∑ j, dw (Z j) := by
  intro Z p q
  have step (j : ZMod h) : Z (j+1) = stdAddChar a * Z j := by
    simp only [Z, wave, mul_add, mul_one, map_add_eq_mul]
    ring
  have ne : stdAddChar a ≠ 1 := by
    intro e
    exact ha (injective_stdAddChar (show stdAddChar a = stdAddChar 0 by simpa using e))
  have shell : p^2 - q^2 = (particleMass m a:ℂ)^2 := by
    unfold p q
    rw [mul_pow, mul_pow, ← mul_sub, cosh_sq_sub_sinh_sq, mul_one]
  rw [scaledEnergy, scaledMomentum, cyclic_square Z _ ne step reg,
    cyclic_potential Z _ (phase_ne a) step reg, ← mul_assoc ((m:ℂ)^2), dispersion, ← shell]
  constructor <;> ring

theorem pulse_jet {z : ℝ → ℂ} {x : ℝ} (p : ℂ)
    (e : HasDerivAt z (p * z x) x) (reg : 1+z x ≠ 0) :
    HasDerivAt (fun y => w (z y)) (p * dw (z x)) x := by
  have h := e.fun_div (e.const_add 1) reg
  unfold w dw
  convert h using 1
  ring

end Toda.Theta
