module

public import TodaFluctuation.CyclicIncident
public import TodaFluctuation.CyclicEnergy
public import TodaFluctuation.Special

/-! Split the incoming and outgoing waves into fixed bounded coefficients. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Toda.Classical Toda.Cyclic Toda.Probe Complex

variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h) (ξ : ℂ)

def base (j : ZMod h) (x : ℝ) := wave b j / single m a ξ j x
def U := reconstruct (base m a b ξ)
def W (j : ZMod h) (x : ℝ) := channel b j - U m a b ξ j x

def profile (k A B : ℂ) (j : ZMod h) (x : ℝ) :=
  exp (k*x) * (A * U m a b ξ j x + B * W m a b ξ j x)

def rate (m : ℝ) (b : ZMod h) := Folded.kappa (particleMass m b)
def X (z : ℂ) := (rate m b z - κ m a b) / (rate m b z - pole m a b)
def Y (z : ℂ) := (-rate m b z - pole m a b) / (-rate m b z - κ m a b)
def incoming (z : ℂ) := profile m a b ξ (rate m b z) 1 (X m a b z)
def outgoing (z : ℂ) := profile m a b ξ (-rate m b z) (Y m a b z) 1

end Toda.Regular
