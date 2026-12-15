module

public import TodaAnalysis.JetsData

/-! The Cauchy parameters for the cyclic solitons. The cross ratio is
an identity with total division in ℂ. Nonzero interaction data are
needed separately to obtain genuine Cauchy denominators. -/
@[expose] public section
noncomputable section
namespace Toda.Waves
open Complex Toda.Classical Toda.Hirota ZMod AddChar

def spectral (x θ : ℂ) := -I * exp (θ + x * I)

private theorem twice (x θ y η : ℂ) :
    spectral x θ * spectral y η = -exp (θ + η + (x+y)*I) := by
  rw [spectral, spectral, mul_mul_mul_comm, neg_mul_neg, I_mul_I, ← exp_add,
    show θ + x*I + (η + y*I) = θ + η + (x+y)*I by ring, neg_one_mul]

private theorem reciprocal (x θ : ℂ) : (spectral x θ)⁻¹ = -spectral (-x) (-θ) := by
  apply inv_eq_of_mul_eq_one_right
  rw [mul_neg, twice]
  simp

private theorem pair (x θ y η : ℂ) :
    (spectral x θ - spectral y η) * (spectral (-y) η - spectral (-x) θ) =
      (exp (θ + η) * 2) * (cosh (θ - η) - cos (x - y)) := by
  rw [sub_mul, mul_sub, mul_sub, twice, twice, twice, twice,
    mul_assoc (exp _) 2, mul_sub 2, two_cosh, two_cos,
    mul_sub (exp _), mul_add (exp _), mul_add (exp _)]
  simp only [← exp_add]
  ring_nf

variable {h : ℕ}

def P (a : ZMod h) (θ : ℂ) := spectral (angle a) θ
def Q (a : ZMod h) (θ : ℂ) := spectral (-(angle a : ℂ)) θ

theorem P_ne (a : ZMod h) (θ : ℂ) : P a θ ≠ 0 :=
  mul_ne_zero (neg_ne_zero.mpr I_ne_zero) (exp_ne_zero _)

theorem Q_ne (a : ZMod h) (θ : ℂ) : Q a θ ≠ 0 :=
  mul_ne_zero (neg_ne_zero.mpr I_ne_zero) (exp_ne_zero _)

theorem diff (a : ZMod h) (θ : ℂ) : P a θ - Q a θ = (particleMass 1 a : ℂ) * exp θ := by
  simp only [P, Q, spectral, exp_add, particleMass, mul_one, ofReal_mul, ofReal_ofNat,
    ofReal_sin, two_sin]
  ring

theorem inv_diff (a : ZMod h) (θ : ℂ) :
    (P a θ)⁻¹ - (Q a θ)⁻¹ = (particleMass 1 a : ℂ) * exp (-θ) := by
  rw [← diff]
  unfold P Q
  rw [reciprocal, reciprocal, neg_neg]
  ring

theorem ratio [NeZero h] (a : ZMod h) (θ : ℂ) : P a θ / Q a θ = stdAddChar a := by
  rw [div_eq_iff (Q_ne a θ), phase_exp, P, Q, spectral, spectral,
    mul_left_comm (exp _), ← exp_add]
  congr 2
  ring

theorem wave_add [NeZero h] (a : ZMod h) (θ : ℂ) (j : ZMod h) :
    wave a (j+1) = wave a j * (P a θ / Q a θ) := by
  rw [ratio, wave, mul_add, mul_one, map_add_eq_mul, wave]

theorem wave_sub [NeZero h] (a : ZMod h) (θ : ℂ) (j : ZMod h) :
    wave a (j-1) = wave a j * (Q a θ / P a θ) := by
  rw [← inv_div, ratio, wave, sub_eq_add_neg, mul_add, mul_neg, mul_one,
    map_add_eq_mul, map_neg_eq_inv, wave]

private theorem denominator (a b : ZMod h) (θ η : ℂ) :
    (P a θ - Q b η) * (P b η - Q a θ) =
      (exp (θ + η) * 2) * (cosh (θ - η) - cos ((angle a : ℂ) + angle b)) := by
  simpa only [P, Q, neg_neg, sub_neg_eq_add] using pair (angle a) θ (-(angle b : ℂ)) η

theorem cross (a b : ZMod h) (θ η : ℂ) :
    interaction a b (θ - η) =
      ((P a θ - P b η) * (Q b η - Q a θ)) / ((P a θ - Q b η) * (P b η - Q a θ)) := by
  rw [denominator]
  unfold interaction P Q
  rw [pair, mul_div_mul_left _ _ (mul_ne_zero (exp_ne_zero _) two_ne_zero)]

theorem split_ne (a b : ZMod h) (θ η : ℂ) (hi : interaction a b (θ - η) ≠ 0) :
    P a θ - Q b η ≠ 0 ∧ P b η - Q a θ ≠ 0 := by
  rw [cross, div_ne_zero_iff] at hi
  exact mul_ne_zero_iff.mp hi.2

variable {N : Type*}

theorem rates_add (m : ℝ) (a : N → ZMod h) (θ : N → ℂ) (i : N) :
    (rateX m a θ + rateT m a θ) i = (m:ℂ) * (P (a i) (θ i) - Q (a i) (θ i)) := by
  rw [Pi.add_apply, rateX, rateT, ← mul_add, cosh_add_sinh, diff]
  unfold particleMass
  push_cast
  ring

theorem rates_sub (m : ℝ) (a : N → ZMod h) (θ : N → ℂ) (i : N) :
    (rateX m a θ - rateT m a θ) i =
      (m:ℂ) * ((P (a i) (θ i))⁻¹ - (Q (a i) (θ i))⁻¹) := by
  rw [Pi.sub_apply, rateX, rateT, ← mul_sub, cosh_sub_sinh, inv_diff]
  unfold particleMass
  push_cast
  ring

variable [LinearOrder N]

theorem product (a : N → ZMod h) (θ : N → ℂ) (S : Finset N) :
    interactions a θ S =
      ∏ i ∈ S, ∏ k ∈ S with i < k,
        ((P (a i) (θ i) - P (a k) (θ k)) * (Q (a k) (θ k) - Q (a i) (θ i))) /
        ((P (a i) (θ i) - Q (a k) (θ k)) * (P (a k) (θ k) - Q (a i) (θ i))) := by
  unfold interactions
  exact Finset.prod_congr rfl fun i _ => Finset.prod_congr rfl fun k _ => cross _ _ _ _

/-- Excludes poles. The numerator of a pair factor may vanish. -/
def Regular (a : N → ZMod h) (θ : N → ℂ) : Prop :=
  ∀ i k, i < k →
    cosh (θ i - θ k) - cos ((angle (a i) : ℂ) + angle (a k)) ≠ 0

theorem regular_of_product [Fintype N] (a : N → ZMod h) (θ : N → ℂ)
    (hi : interactions a θ Finset.univ ≠ 0) : Regular a θ := by
  intro i k hik
  have g : interaction (a i) (a k) (θ i - θ k) ≠ 0 :=
    Finset.prod_ne_zero_iff.mp (Finset.prod_ne_zero_iff.mp hi i (Finset.mem_univ _)) k
      (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hik⟩)
  exact (div_ne_zero_iff.mp g).2

theorem separate_of_regular [NeZero h] (a : N → ZMod h) (θ : N → ℂ)
    (ha : ∀ i, a i ≠ 0) (hr : Regular a θ) (i k : N) :
    P (a i) (θ i) - Q (a k) (θ k) ≠ 0 := by
  have g (j l : N) (hjl : j < l) :
      (P (a j) (θ j) - Q (a l) (θ l)) * (P (a l) (θ l) - Q (a j) (θ j)) ≠ 0 := by
    rw [denominator]
    exact mul_ne_zero (mul_ne_zero (exp_ne_zero _) two_ne_zero) (hr j l hjl)
  rcases lt_trichotomy i k with l|rfl|l
  · exact (mul_ne_zero_iff.mp (g i k l)).1
  · rw [diff]
    exact mul_ne_zero (ofReal_ne_zero.mpr (particle_positive (ha i) one_pos).ne') (exp_ne_zero _)
  · exact (mul_ne_zero_iff.mp (g k i l)).2

theorem separate [NeZero h] [Fintype N] (a : N → ZMod h) (θ : N → ℂ)
    (ha : ∀ i, a i ≠ 0) (hi : interactions a θ Finset.univ ≠ 0) (i k : N) :
    P (a i) (θ i) - Q (a k) (θ k) ≠ 0 :=
  separate_of_regular a θ ha (regular_of_product a θ hi) i k

end Toda.Waves
