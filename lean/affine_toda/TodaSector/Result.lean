module

public import TodaSector.Relative
public import Mathlib.Analysis.Calculus.LogDeriv

/-! The relative heat contour formula of the net count, part 2, step 3. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

open Toda.Generation (Realizes CZero)

def phaseIntegral (f : ℂ → ℂ) (a c t : ℝ) :=
  (2 * Real.pi * I : ℂ)⁻¹ • contour (fun z => weight t z * f z) a c

variable [SecondCountableTopology E] {B : E →ₗ.[ℂ] E} {w : ℂ}
variable (s : Sectorial A α v) (r : Sectorial B α v)
  (ha : a < α) (hc : v < c) (hp : 0 < c) (ht : 0 < t)
  (x : -w ∈ A.resolventSet) (y : -w ∈ B.resolventSet)
  (h : Summable (R B w - R A w).singularValue)

include s r ha hc hp ht x y h

theorem relative_integral {f : ℂ → ℂ} (e : ∀ z ∈ frame a c, Schatten.trace (R B z - R A z) = f z) :
    Schatten.HasTrace (heatIntegral A a c t - heatIntegral B a c t) (phaseIntegral f a c t) := by
  have p := trace_smul ((2 * Real.pi * I : ℂ)⁻¹) (relative_contour s r ha hc hp ht x y h e)
  unfold heatIntegral
  rw [neg_mul,neg_mul,inv_neg,neg_smul,neg_smul,neg_sub_neg,← smul_sub]
  exact p

variable {G H : E → E → Prop} {U V : ℝ → E →L[ℂ] E}
  (p : Realizes G A) (u : CZero G U) (q : Realizes H B) (j : CZero H V)
include p u q j

theorem relative_heat :
    Schatten.HasTrace (U t - V t)
      (phaseIntegral (fun z => Schatten.trace (R B z - R A z)) a c t) := by
  rw [← heat_formula p u (numerical_strip s.numerical) ha hc hp ht,
      ← heat_formula q j (numerical_strip r.numerical) ha hc hp ht]
  exact relative_integral s r ha hc hp ht x y h (fun _ _ => rfl)

theorem determinant_heat {d : ℂ → ℂ}
    (hd : ∀ z ∈ frame a c, Schatten.trace (R B z - R A z) = logDeriv d z) :
    Schatten.HasTrace (U t - V t) (phaseIntegral (logDeriv d) a c t) := by
  rw [← heat_formula p u (numerical_strip s.numerical) ha hc hp ht,
      ← heat_formula q j (numerical_strip r.numerical) ha hc hp ht]
  exact relative_integral s r ha hc hp ht x y h hd

end Toda.Sector
