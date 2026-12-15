module

public import TodaWell.Erf

@[expose] public section
noncomputable section
namespace Toda.Well
open Filter Topology Complex MeasureTheory Set Toda.Channel

variable {a c t M : ℝ} {z b : ℂ}

open Toda.Sector (Sectorial R)
open Toda.Generation (Realizes CZero)

variable {ι : Type} [Fintype ι] {m : ι → ℝ} {d : ℂ → ℂ}
  {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [SecondCountableTopology E] {A B : E →ₗ.[ℂ] E} {α v : ℝ} {w : ℂ}
  {G H : E → E → Prop} {U V : ℝ → E →L[ℂ] E}

theorem error_function (s : Sectorial A α v) (r : Sectorial B α v)
    (x : -w ∈ A.resolventSet) (y : -w ∈ B.resolventSet)
    (h : Summable (R B w - R A w).singularValue)
    (p : Realizes G A) (u : CZero G U) (q : Realizes H B) (j : CZero H V)
    (hm : ∀ i, 0 < m i) (C : ∀ i, Family (m i))
    (fac : Factorizes m (fun i => transmission (channels (C i))) d)
    (hd : LogIdentity m A B d) (ht : 0 < t) :
    Schatten.HasTrace (U t - V t) (↑(∑ i, sumErf (m i) t (level (m i) (C i))) : ℂ) := by
  have e := net_count s r x y h p u q j (fun i => channels (C i)) fac hd ht
  rw [ofReal_sum]
  convert e using 1
  exact Finset.sum_congr rfl fun i _ => (contribution_erf (hm i) (C i) ht).symm

end Toda.Well
