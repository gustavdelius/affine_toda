module

public import TodaSector.Trace
public import TodaSector.Edges

/-! Pass the trace through a three-sided contour with a nuclear majorant. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

open Toda.Schatten (HasTrace)
variable [SecondCountableTopology E]

def frame (a c : ℝ) : Set ℂ :=
  {z | (z.re = a ∧ |z.im| ≤ c) ∨ (a ≤ z.re ∧ |z.im| = c)}

variable {F : ℂ → E →L[ℂ] E} {d : ℂ → ℂ} {m : ℂ → ℝ}

theorem trace_contour (hp : 0 < c)
    (i : ∀ y : ℝ, c ≤ |y| → IntegrableOn (fun x : ℝ => F (x+y*I)) (Ioi a))
    (j : IntervalIntegrable (fun y : ℝ => F (a+y*I)) volume (-c) c)
    (h : ∀ z ∈ frame a c, HasTrace (F z) (d z))
    (b : ∀ z ∈ frame a c, (F z).nuclearENorm.toReal ≤ m z)
    (k : ∀ y : ℝ, IntegrableOn (fun x : ℝ => m (x+y*I)) (Ioi a))
    (l : Continuous m) :
    HasTrace (contour F a c) (contour d a c) := by
  have r (y : ℝ) (hy : |y| = c) : HasTrace (ray F a y) (ray d a y) := by
    have p : ∀ᵐ x : ℝ ∂volume.restrict (Ioi a), (↑x + y*I : ℂ) ∈ frame a c := by
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
      exact .inr ⟨by simpa using (mem_Ioi.mp hx).le,by simpa using hy⟩
    exact trace_integral (i y hy.ge) (p.mono fun _ hx => h _ hx)
      (p.mono fun _ hx => b _ hx) (k y)
  have q : HasTrace (vertical F a c) (vertical d a c) := by
    have a' : -c ≤ c := by linarith
    have p : ∀ᵐ y : ℝ ∂volume.restrict (Ioc (-c) c), (↑a + y*I : ℂ) ∈ frame a c := by
      filter_upwards [ae_restrict_mem measurableSet_Ioc] with y hy
      exact .inl ⟨by simp,by simpa using (abs_le.mpr ⟨hy.1.le,hy.2⟩ : |y| ≤ c)⟩
    have w : Continuous (fun y : ℝ => m (a+y*I)) :=
      l.comp (show Continuous (fun y : ℝ => (a:ℂ)+y*I) by fun_prop)
    unfold vertical
    rw [intervalIntegral.integral_of_le a',intervalIntegral.integral_of_le a']
    exact trace_smul I (trace_integral ((intervalIntegrable_iff_integrableOn_Ioc_of_le a').mp j)
      (p.mono fun _ hx => h _ hx) (p.mono fun _ hx => b _ hx) (w.integrableOn_Icc.mono_set Ioc_subset_Icc_self))
  exact trace_sub (trace_sub (r (-c) (by rw [abs_neg,abs_of_pos hp])) (r c (abs_of_pos hp))) q

end Toda.Sector
