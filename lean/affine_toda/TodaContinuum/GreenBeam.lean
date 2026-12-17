module

public import TodaContinuum.GreenFTC

/-! Variation of parameters for each scalar component. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Complex Set
def beam (k : ℂ) (u v : ℝ → ℂ) (t : ℝ) := exp (k*t) * u t + exp (-k*t) * v t
def slope (k : ℂ) (u v : ℝ → ℂ) (t : ℝ) := k * (exp (k*t) * u t - exp (-k*t) * v t)

theorem plane (k : ℂ) (t : ℝ) :
    HasDerivAt (fun y : ℝ => exp (k*y)) (exp (k*t)*k) t := by
  simpa only [Complex.ofReal_one,mul_one] using! ((hasDerivAt_id' t).ofReal_comp.const_mul k).cexp

theorem beam_d {u v : ℝ → ℂ} {t : ℝ} {k p q a : ℂ}
    (h : HasDerivAt u p t) (g : HasDerivAt v q t)
    (e : exp (k*t) * p = a) (f : exp (-k*t) * q = -a) :
    HasDerivAt (beam k u v) (slope k u v t) t ∧
    HasDerivAt (slope k u v) (k^2 * beam k u v t + 2*k*a) t := by
  have i := (plane k t).mul h
  have j := (plane (-k) t).mul g
  constructor
  · refine (i.add j).congr_deriv ?_
    rw [e,f,slope]
    ring
  · refine ((i.sub j).const_mul k).congr_deriv ?_
    rw [e,f,beam]
    ring

variable {A : ℝ} {C : Type*} [DecidableEq C] {κ : C → ℂ} {P Y Z : C → ℝ → ℂ}

structure Bump (A : ℝ) (P : C → ℝ → ℂ) : Prop where
  c : ∀ i, Continuous (P i)
  off : ∀ i t, t ∉ Icc (-A) A → P i t = 0

variable (A κ P Y)

def lp (i b : C) (t : ℝ) := (1 : Matrix C C ℂ) i b +
    front A (fun y => out κ P i y y * Y b y) t
def lm (i b : C) (t : ℝ) := -front A (fun y => out κ P i y (-y) * Y b y) t
def rm (i b : C) (t : ℝ) := (1 : Matrix C C ℂ) b i +
    back A (fun y => Y b y * inc κ P i y y) t
def rp (i b : C) (t : ℝ) := -back A (fun y => Y b y * inc κ P i y (-y)) t

def westWave (b : C) : Toda.Wronskian.Wave C where
  f i := beam (κ i) (lp A κ P Y i b) (lm A κ P Y i b)
  d i := slope (κ i) (lp A κ P Y i b) (lm A κ P Y i b)
def eastWave (b : C) : Toda.Wronskian.Wave C where
  f i t := κ b / κ i * beam (-κ i) (rm A κ P Y i b) (rp A κ P Y i b) t
  d i t := κ b / κ i * slope (-κ i) (rm A κ P Y i b) (rp A κ P Y i b) t

end Toda.Green
