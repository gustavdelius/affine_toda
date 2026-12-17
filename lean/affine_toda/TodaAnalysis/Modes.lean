module

public import TodaAnalysis.Jets
public import TodaAnalysis.Stress

@[expose] public section
noncomputable section
namespace Toda.Hirota
open Toda.Theta

variable {N : Type*} {h : ℕ} [NeZero h]

def moved (c : ZMod h → Finset N → ℂ) (a : N → ℂ) (x : ℝ) (j : ZMod h) :=
  move (c j) a x

variable [Fintype N]

def row (c : ZMod h → Finset N → ℂ) (r : Finset N → ℂ) (j : ZMod h) :=
  ∑ s, c j s * r s

end Toda.Hirota
