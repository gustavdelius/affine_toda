module

public import TodaProof.WavesBridge
public import TodaAnalysis.Schrodinger

/-! The coefficient of the incident amplitude gives the fluctuation equation.
Extract the odd term by evaluating a quadratic at +1 and -1. -/
@[expose] public section
noncomputable section
namespace Toda.Probe
open Complex Toda.Domain
open Toda.Classical (bilinear)

def Smooth (u : ℝ → ℂ) := Differentiable ℝ u ∧ Differentiable ℝ (deriv u)

theorem smooth_sub {u v : ℝ → ℂ} (a : Smooth u) (b : Smooth v) : Smooth (u-v) := by
  have e : deriv (u-v) = deriv u - deriv v := funext fun x => deriv_sub (a.1 x) (b.1 x)
  exact ⟨a.1.sub b.1, e.symm ▸ a.2.sub b.2⟩

theorem smooth_div {u v : ℝ → ℂ} (a : Smooth u) (b : Smooth v) (hv : ∀ x, v x ≠ 0) :
    Smooth (u/v) := by
  have e : deriv (u/v) = (deriv u * v - u * deriv v) / (v^2) :=
    funext fun x => deriv_div (a.1 x) (b.1 x) (hv x)
  refine ⟨a.1.div b.1 hv, ?_⟩
  rw [e]
  exact ((a.2.mul b.1).sub (a.1.mul b.2)).div (b.1.pow 2) (fun x => pow_ne_zero _ (hv x))

theorem temporal (A B w : ℂ) :
    bilinear (fun t : ℝ => A + B * exp (w*t)) 0 = A*B*w^2 := by
  have d (t : ℝ) : HasDerivAt (fun t : ℝ => B * exp (w*t)) (B * exp (w*t)*w) t := by
    simpa only [ofReal_one, mul_one, mul_assoc] using
      (((hasDerivAt_id' t).ofReal_comp.const_mul w).cexp.const_mul B)
  have e : deriv (fun t : ℝ => A + B * exp (w*t)) =
      fun t : ℝ => B * exp (w*t)*w := funext fun t => ((d t).const_add A).deriv
  rw [bilinear, e, ((d 0).mul_const w).deriv]
  simp only [ofReal_zero, mul_zero, exp_zero]
  ring

variable {h : ℕ} [NeZero h]
abbrev Profile (h : ℕ) := ZMod h → ℝ → ℂ

def vacuumEq (m : ℂ) (T : Profile h) : Prop :=
  ∀ j x, bilinear (T j) x = m^2 * (T j x ^ 2 - T (j-1) x * T (j+1) x)

def excited (m w : ℂ) (T S : Profile h) (r : ℂ) : Prop :=
  ∀ j x, bilinear (T j + r • S j) x - T j x * (r*S j x) * w^2 =
    m^2 * ((T j x + r*S j x)^2 -
      (T (j-1) x + r*S (j-1) x) * (T (j+1) x + r*S (j+1) x))

def weight (m : ℂ) (T : Profile h) (j : ZMod h) (x : ℝ) :=
  m^2 * T (j-1) x * T (j+1) x / T j x ^ 2

def modeEq (m z : ℂ) (T v : Profile h) : Prop :=
  ∀ j x, deriv (deriv (v j)) x + z * v j x =
    weight m T j x * (2 * v j x - v (j-1) x - v (j+1) x)

private theorem expand (u v : ℝ → ℂ) (a : Smooth u) (b : Smooth v) (r : ℂ) (x : ℝ) :
    bilinear (u + r • v) x = (u x + r*v x) *
      (deriv (deriv u) x + r*deriv (deriv v) x) - (deriv u x + r*deriv v x)^2 := by
  have d : deriv (r • v) = r • deriv v := funext fun y => deriv_const_smul r (b.1 y)
  have e : deriv (u + r • v) = deriv u + r • deriv v := by
    rw [← d]
    exact funext fun y => deriv_add (a.1 y) (b.1.const_smul r y)
  rw [bilinear, e, deriv_add (a.2 x) (b.2.const_smul r x), deriv_const_smul r (b.2 x)]
  rfl

theorem twice_mul (u v : ℝ → ℂ) (a : Smooth u) (b : Smooth v) (x : ℝ) :
    deriv (deriv (u*v)) x = deriv (deriv u) x * v x + deriv u x * deriv v x +
      (deriv u x * deriv v x + u x * deriv (deriv v) x) := by
  have d : deriv (u*v) = deriv u * v + u * deriv v :=
    funext fun y => deriv_mul (a.1 y) (b.1 y)
  rw [d, deriv_add (a.2.mul b.1 x) (a.1.mul b.2 x), deriv_mul (a.2 x) (b.1 x),
    deriv_mul (a.1 x) (b.2 x)]

omit [NeZero h] in
theorem linearize {T S : Profile h} {m w : ℂ}
    (ht : ∀ j, Smooth (T j)) (hs : ∀ j, Smooth (S j)) (nz : ∀ j x, T j x ≠ 0)
    (bg : vacuumEq m T) (plus : excited m w T S 1) (minus : excited m w T S (-1)) :
    modeEq m (-w^2) T (S/T) := by
  let v := S/T
  have hv (j) : Smooth (v j) := smooth_div (hs j) (ht j) (nz j)
  have prod (j) : S j = T j * v j := by
    funext x
    exact (mul_div_cancel₀ _ (nz j x)).symm
  intro j x
  have a := plus j x
  have b := minus j x
  have c := bg j x
  rw [bilinear] at c
  rw [expand _ _ (ht j) (hs j), prod j, prod (j-1), prod (j+1), twice_mul _ _ (ht j) (hv j),
    deriv_mul ((ht j).1 x) ((hv j).1 x)] at a b
  change deriv (deriv (v j)) x + _ * v j x = weight m T j x * (2*v j x-v (j-1) x-v (j+1) x)
  simp only [Pi.mul_apply] at a b
  unfold weight
  field_simp [nz]
  linear_combination a / 2 - b / 2 - 2 * v j x * c

end Toda.Probe
