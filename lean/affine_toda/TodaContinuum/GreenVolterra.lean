module

public import TodaContinuum.GreenGrid
public import TodaResolvent.PaisConsistency

/-! Integral equations for the two sampled column factors. The right
column is written in the dual normalization of the Green kernel. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}

open Complex Toda.Wronskian
variable {C : Type*} (κ : C → ℂ) (P Q : C → ℝ → ℂ)

def inc (b : C) (s t : ℝ) := P b s * exp (κ b * t)
def out (b : C) (s t : ℝ) := exp (-κ b * t) / (2*κ b) * Q b s

variable [Fintype C]

def lowerK (s t : ℝ) :=
  (∑ c, P c s * green (κ c) s t * Q c t) - ∑ c, inc κ P c s s * out κ Q c t t

theorem lower_cont (p : ∀ c, Continuous (P c)) (q : ∀ c, Continuous (Q c)) :
    Continuous (Function.uncurry (lowerK κ P Q)) := by
  change Continuous (fun u : ℝ × ℝ => lowerK κ P Q u.1 u.2)
  simp only [lowerK,inc,out,green]
  fun_prop

structure Volterra (μ : Measure ℝ) (A : ℝ) (Y Z : C → ℝ → ℂ) : Prop where
  p : ∀ c, Continuous (P c)
  q : ∀ c, Continuous (Q c)
  y : ∀ c, Continuous (Y c)
  z : ∀ c, Continuous (Z c)
  left : ∀ b t, t ∈ Set.Icc (-A) A →
    Y b t + (∫ s, lowerK κ P Q t s * Y b s ∂μ) = inc κ P b t t
  right : ∀ b t, t ∈ Set.Icc (-A) A →
    Z b t + (∫ s, Z b s * lowerK κ P Q s t ∂μ) = out κ Q b t t

def leftFn (κ : C → ℂ) (Q Y : C → ℝ → ℂ) (r : ℝ → ℝ) (i b : C) (s : ℝ) :=
  if s < 0 then out κ Q i s (r s) * Y b s else 0

def rightFn (κ : C → ℂ) (P Z : C → ℝ → ℂ) (r : ℝ → ℝ) (i b : C) (s : ℝ) :=
  if s < 0 then 0 else Z b s * inc κ P i s (r s)

variable [DecidableEq C] (μ : Measure ℝ) (Y Z : C → ℝ → ℂ)

def lpos (i b : C) := (1 : Matrix C C ℂ) i b + ∫ s, leftFn κ Q Y id i b s ∂μ
def lneg (i b : C) := -(∫ s, leftFn κ Q Y Neg.neg i b s ∂μ)
def rneg (i b : C) := (1 : Matrix C C ℂ) b i + ∫ s, rightFn κ P Z id i b s ∂μ
def rpos (i b : C) := -(∫ s, rightFn κ P Z Neg.neg i b s ∂μ)

structure Cut (f g : C → Wave C) : Prop where
  left : ∀ b i, (f b).f i 0 = lpos κ Q μ Y i b + lneg κ Q μ Y i b
  leftD : ∀ b i, (f b).d i 0 = κ i * (lpos κ Q μ Y i b - lneg κ Q μ Y i b)
  right : ∀ b i, (g b).f i 0 = κ b / κ i * (rneg κ P μ Z i b + rpos κ P μ Z i b)
  rightD : ∀ b i, (g b).d i 0 = κ b * (rpos κ P μ Z i b - rneg κ P μ Z i b)

end Toda.Green
