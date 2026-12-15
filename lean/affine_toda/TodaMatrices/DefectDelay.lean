module

public import TodaClassical.SumRule
public import Mathlib.Tactic.FieldSimp

/-! Regular one-soliton sewing in the ratio coordinates of Chapter 40.
Write q=i exp(iγ), r=i exp(−iγ). Then qr=−1, w=−q² and w⁻¹=−r².
The mass ratio mₐ/m is r−q. -/
@[expose] public section
noncomputable section
namespace Toda.Defect
open Complex Toda.Classical

def delay (γ u : ℂ) := (exp (-u) - I*exp (γ*I)) / (exp (-u) - I*exp (-(γ*I)))
def delayMinus (γ θ θd χ : ℂ) := delay γ (θ-θd-χ)
def delayPlus (γ θ θd χ : ℂ) := delay γ (θd-θ-χ)

theorem reversal (γ θ θd χ : ℂ) : delayPlus γ θ θd χ = delayMinus γ (-θ) (-θd) χ := by
  unfold delayPlus delayMinus
  rw [show -θ- -θd-χ = θd-θ-χ by ring]

theorem phases (γ : ℂ) :
    let q := I * exp (γ*I)
    let r := I * exp (-(γ*I))
    q*r = -1 ∧ r-q = 2*sin γ ∧ -q^2 = exp (2*γ*I) ∧ -r^2 = (exp (2*γ*I))⁻¹ := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [mul_mul_mul_comm, I_mul_I, ← exp_add, add_neg_cancel, exp_zero, mul_one]
  · rw [← neg_mul, exp_mul_I, exp_mul_I, cos_neg, sin_neg]
    linear_combination -2 * sin γ * I_sq
  · rw [mul_pow, I_sq, neg_mul, one_mul, neg_neg, sq, ← exp_add]
    congr 1
    ring
  · rw [mul_pow, I_sq, neg_mul, one_mul, neg_neg, sq, ← exp_add, ← exp_neg]
    congr 1
    ring

/-- At j use y=ω^(ja)E. The two neighboring phases are −q²y and −r²y. -/
def faceF (q r z y : ℂ) := ((1-q^2*y)*(1-r^2*z*y))/((1+y)*(1+z*y))
def faceG (r z y : ℂ) := ((1-r^2*y)*(1+z*y))/((1+y)*(1-r^2*z*y))

def logP (z y : ℂ) := y/(1+y) - z*y/(1+z*y)
def logR (r z y : ℂ) := (-r^2*z*y)/(1-r^2*z*y) - y/(1+y)
def weight (z y : ℂ) := y/((1+y)*(1+z*y))

def regular (r z y : ℂ) : Prop := 1+y ≠ 0 ∧ 1+z*y ≠ 0 ∧ 1-r^2*z*y ≠ 0

private theorem plus_residual {q r z y : ℂ} (qr : q*r = -1) (h : regular r z y) (x : ℂ) :
    (r-q)*x*logP z y - (faceF q r z y - 1) =
      (r-q) * (x*(1-z)-(q-r*z)) * weight z y := by
  obtain ⟨a,b,_⟩ := h
  unfold logP faceF weight
  rw [div_sub_div _ _ a b, div_sub_one (mul_ne_zero a b), ← mul_div_assoc, ← sub_div, ← mul_div_assoc]
  apply congrArg (fun t : ℂ => t / ((1+y)*(1+z*y)))
  linear_combination (-z*y^2*(q*r-1) + (1+z)*y)*qr

private theorem minus_residual {q r z y : ℂ} (qr : q*r = -1) (h : regular r z y) (x : ℂ) :
    -(r-q)*logR r z y - x*(faceG r z y - 1) =
      (r-q)*r*(x*(1-z)-(q-r*z)) * (y/((1+y)*(1-r^2*z*y))) := by
  obtain ⟨a,_,b⟩ := h
  unfold logR faceG
  field_simp
  linear_combination ((r-q)*y+x*(1-z)*y)*qr

/-- The two light-cone equations after removing the overall mσ and m e^θ
respectively. y₀,y,y₁ are the phases at j−1,j,j+1. For type I₊ reverse
time and invert σ. A class shift is absorbed into the effective rapidity. -/
def sewn (q r x z y₀ y y₁ : ℂ) : Prop :=
  (r-q)*x*(logP z y₀ - logP z y) = faceF q r z y₀ - faceF q r z y ∧
  -(r-q)*(logR r z y - logR r z y₁) = x*(faceG r z y - faceG r z y₁)

theorem sewing {q r x z y₀ y y₁ : ℂ} (qr : q*r = -1)
    (a : regular r z y₀) (b : regular r z y) (c : regular r z y₁)
    (d : x*(1-z) = q-r*z) : sewn q r x z y₀ y y₁ := by
  have e := plus_residual qr a x
  have f := plus_residual qr b x
  have g := minus_residual qr b x
  have k := minus_residual qr c x
  rw [d, sub_self] at e f g k
  constructor
  · linear_combination e - f
  · linear_combination g - k

theorem delay_iff {γ u z y₀ y y₁ : ℂ}
    (hd : exp (-u) - I*exp (-(γ*I)) ≠ 0) (hs : sin γ ≠ 0)
    (a : regular (I*exp (-(γ*I))) z y₀) (b : regular (I*exp (-(γ*I))) z y)
    (c : regular (I*exp (-(γ*I))) z y₁) (hw : weight z y₀ ≠ weight z y) :
    sewn (I*exp (γ*I)) (I*exp (-(γ*I))) (exp (-u)) z y₀ y y₁ ↔ z = delay γ u := by
  obtain ⟨qr, s, _, _⟩ := phases γ
  unfold delay
  rw [eq_div_iff hd]
  constructor
  · intro h
    have e := plus_residual qr a (exp (-u))
    have f := plus_residual qr b (exp (-u))
    have v : (I*exp (-(γ*I)) - I*exp (γ*I)) *
        (exp (-u)*(1-z)-(I*exp (γ*I)-I*exp (-(γ*I))*z)) *
        (weight z y₀ - weight z y) = 0 := by linear_combination h.1 - e + f
    rw [s] at v
    have k := (mul_eq_zero.mp ((mul_eq_zero.mp v).resolve_right (sub_ne_zero.mpr hw))).resolve_left
      (mul_ne_zero (by norm_num) hs)
    linear_combination -k
  · intro h
    apply sewing qr a b c
    linear_combination -h

private theorem collision {z u v : ℂ} (hu : 1+u ≠ 0) (hu' : 1+z*u ≠ 0)
    (hv : 1+v ≠ 0) (hv' : 1+z*v ≠ 0) (hne : u ≠ v)
    (e : weight z u = weight z v) : 1-z*u*v = 0 := by
  unfold weight at e
  rw [div_eq_div_iff (mul_ne_zero hu hu') (mul_ne_zero hv hv')] at e
  have p : (u-v)*(1-z*u*v) = 0 := by linear_combination e
  exact (mul_eq_zero.mp p).resolve_left (sub_ne_zero.mpr hne)

private theorem separate {r z y₀ y y₁ : ℂ} (a : regular r z y₀)
    (b : regular r z y) (c : regular r z y₁)
    (e : y = -r^2*y₁) (n : y₀ ≠ y) (m : y ≠ y₁) (w : weight z y₀ = weight z y) :
    y/((1+y)*(1-r^2*z*y)) ≠ y₁/((1+y₁)*(1-r^2*z*y₁)) := by
  have p := collision a.1 a.2.1 b.1 b.2.1 n w
  intro he
  have r1 : 1+(-r^2*z)*y ≠ 0 := by simpa only [neg_mul, ← sub_eq_add_neg] using b.2.2
  have r2 : 1+(-r^2*z)*y₁ ≠ 0 := by simpa only [neg_mul, ← sub_eq_add_neg] using c.2.2
  have t := collision b.1 r1 c.1 r2 m (by simpa only [weight, neg_mul, ← sub_eq_add_neg] using he)
  have h : z*y*(y₀-y) = 0 := by linear_combination t - p - z*y*e
  have hy := (mul_eq_zero.mp h).resolve_right (sub_ne_zero.mpr n)
  rw [mul_right_comm z y₀ y, hy, zero_mul, sub_zero] at p
  exact one_ne_zero p

/-- Both light-cone equations together determine z even if the first equation
alone happens to have equal adjacent weights. -/
theorem regular_delay {γ u z y₀ y y₁ : ℂ}
    (hd : exp (-u) - I*exp (-(γ*I)) ≠ 0) (hs : sin γ ≠ 0)
    (a : regular (I*exp (-(γ*I))) z y₀) (b : regular (I*exp (-(γ*I))) z y)
    (c : regular (I*exp (-(γ*I))) z y₁)
    (e : y = -(I*exp (-(γ*I)))^2*y₁) (n : y₀ ≠ y) (m : y ≠ y₁) :
    sewn (I*exp (γ*I)) (I*exp (-(γ*I))) (exp (-u)) z y₀ y y₁ ↔ z = delay γ u := by
  by_cases hw : weight z y₀ = weight z y
  · obtain ⟨qr, s, _, _⟩ := phases γ
    unfold delay
    rw [eq_div_iff hd]
    constructor
    · intro h
      have g := minus_residual qr b (exp (-u))
      have k := minus_residual qr c (exp (-u))
      have v := separate a b c e n m hw
      rw [← sub_ne_zero] at v
      have r := mul_ne_zero I_ne_zero (exp_ne_zero (-(γ*I)))
      have d : (I*exp (-(γ*I)) - I*exp (γ*I)) * (I*exp (-(γ*I))) *
          (exp (-u)*(1-z)-(I*exp (γ*I)-I*exp (-(γ*I))*z)) *
          (y/((1+y)*(1-(I*exp (-(γ*I)))^2*z*y)) -
            y₁/((1+y₁)*(1-(I*exp (-(γ*I)))^2*z*y₁))) = 0 := by
        linear_combination h.2 - g + k
      rw [s] at d
      have j := (mul_eq_zero.mp ((mul_eq_zero.mp d).resolve_right v)).resolve_left
        (mul_ne_zero (mul_ne_zero (by norm_num) hs) r)
      linear_combination -j
    · intro h
      apply sewing qr a b c
      linear_combination -h
  exact delay_iff hd hs a b c hw

open AddChar ZMod
variable {h : ℕ} [NeZero h]

def backward (a : ZMod h) := I*exp (-((angle a : ℂ)*I))

theorem phase_previous (a j : ZMod h) (E : ℂ) :
    wave a (j-1)*E = -(backward a)^2*(wave a j*E) := by
  rw [backward, (phases (angle a)).2.2.2, ← phase_exp, wave, wave, mul_sub,
    mul_one, sub_eq_add_neg, map_add_eq_mul, map_neg_eq_inv, mul_comm (stdAddChar (a*j)), mul_assoc]

private theorem distinct {a : ZMod h} (ha : a ≠ 0) {E : ℂ} (he : E ≠ 0) (j : ZMod h) :
    wave a j*E ≠ wave a (j+1)*E := by
  intro bad
  have e := mul_right_cancel₀ he bad
  rw [wave, wave, injective_stdAddChar.eq_iff, mul_add, mul_one] at e
  exact ha (add_left_cancel (show a*j+a = a*j+0 by rw [add_zero]; exact e.symm))

/-- At every x,t take E = pulse a m θ ξ x t. The only exclusions are zero
denominators, the zero species and the zero incoming exponential. -/
theorem cyclic_delay {a : ZMod h} (ha : a ≠ 0) (j : ZMod h) {E : ℂ} (he : E ≠ 0)
    {u z : ℂ} (hd : exp (-u) - backward a ≠ 0)
    (reg : ∀ k, 1+wave a k*E ≠ 0 ∧ 1+z*(wave a k*E) ≠ 0) :
    sewn (I*exp ((angle a : ℂ)*I)) (backward a) (exp (-u)) z
      (wave a (j-1)*E) (wave a j*E) (wave a (j+1)*E) ↔ z = delay (angle a) u := by
  have rr (k : ZMod h) : regular (backward a) z (wave a k*E) := by
    refine ⟨(reg k).1,(reg k).2,?_⟩
    have r := (reg (k-1)).2
    rw [phase_previous, neg_mul, mul_neg, ← sub_eq_add_neg] at r
    rwa [mul_assoc, mul_left_comm]
  have hs : sin (angle a : ℂ) ≠ 0 := by
    rw [← ofReal_sin, Ne, ofReal_eq_zero]
    intro e
    have p := particle_positive ha (show (0:ℝ)<1 by norm_num)
    simp [particleMass,e] at p
  apply regular_delay hd hs (rr (j-1)) (rr j) (rr (j+1))
  · simpa only [add_sub_cancel_right, backward] using phase_previous a (j+1) E
  · simpa only [sub_add_cancel] using distinct ha he (j-1)
  · exact distinct ha he j

end Toda.Defect
