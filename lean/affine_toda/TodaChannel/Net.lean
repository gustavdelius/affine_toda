module

public import TodaChannel.Mass
public import TodaChannel.Orders
public import TodaChannel.RationalProduct

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

open Toda.Generation (Realizes CZero)

/-- Channels at one mass. The rational functions are written in k, with z_b = i k / m_b.
Reciprocity is an identity away from finitely many exceptional arguments. -/
structure Channels where
  Index : Type
  finite : Fintype Index
  p : Index → RatFunc ℂ
  bar : Equiv.Perm Index
  reciprocal : ∀ i, ∀ᶠ k in cofinite, reduced (p i) k * reduced (p (bar i)) (-k) = 1
  regular : letI := finite
            ∀ k : ℝ, k ≠ 0 → meromorphicOrderAt (reduced (∏ i, p i)) (k : ℂ) = 0

def transmission (C : Channels) : ℂ → ℂ :=
  letI := C.finite
  reduced (∏ i, C.p i)

theorem level_hypotheses (C : Channels) : RationalLevel (transmission C) := by
  let := C.finite
  exact product_level C.p C.bar C.reciprocal C.regular

def contribution (M t : ℝ) (C : Channels) := evaluated M t (divisor (level_hypotheses C))

variable {ι : Type} [Fintype ι] {m : ι → ℝ} {X : ι → ℂ → ℂ} {d : ℂ → ℂ}
  {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [SecondCountableTopology E] {A B : E →ₗ.[ℂ] E} {α v : ℝ}
  {G H : E → E → Prop} {U V : ℝ → E →L[ℂ] E}

def LogIdentity (m : ι → ℝ) (A B : E →ₗ.[ℂ] E) (d : ℂ → ℂ) :=
  ∀ z, physical m z → -z ∈ A.resolventSet → -z ∈ B.resolventSet → d z ≠ 0 →
    Schatten.trace (R B z - R A z) = logDeriv d z

variable (s : Sectorial A α v) (r : Sectorial B α v)
  (x : -w ∈ A.resolventSet) (y : -w ∈ B.resolventSet)
  (h : Summable (R B w - R A w).singularValue)
  (p : Realizes G A) (u : CZero G U) (q : Realizes H B) (j : CZero H V)
include s r x y h p u q j

theorem trace_levels (D : ∀ i, Divisor (X i)) (fac : Factorizes m X d)
    (hd : LogIdentity m A B d) (ht : 0 < t) :
    Schatten.HasTrace (U t - V t) (∑ i, evaluated (m i) t (D i)) := by
  obtain ⟨a,c,ha,hc,hp,en⟩ := large_frame m D α v
  rw [← mass_formula fac en hp ht]
  refine determinant_heat s r ha hc hp ht x y h p u q j ?_
  intro z hz
  have ph : physical m z := fun i => frame_slit (en i).1 hp hz
  have n (i : ι) := (on_frame (D i) (en i) hp hz).2.1
  apply hd z ph (frame_bound s ha hc hz).1 (frame_bound r ha hc hz).1
  rw [fac z ph n]
  exact Finset.prod_ne_zero_iff.mpr (fun i _ => n i)

/-- Chapter 19, net count, part 2. No contour or choice of roots is assumed. -/
theorem net_count (C : ι → Channels) (fac : Factorizes m (transmission ∘ C) d)
    (hd : LogIdentity m A B d) (ht : 0 < t) :
    Schatten.HasTrace (U t - V t) (∑ i, contribution (m i) t (C i)) :=
  trace_levels s r x y h p u q j (X := transmission ∘ C)
    (fun i => divisor (level_hypotheses (C i))) fac hd ht

end Toda.Channel
