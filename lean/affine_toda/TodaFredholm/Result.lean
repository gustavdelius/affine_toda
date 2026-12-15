module

public import TodaFredholm.Perturbation
public import TodaWell.SpectrumSupport
public import TodaFredholm.FirstOrder

@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

open Toda.Sector (R)
open Toda.Generation (Realizes)
variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop} {w z : ℂ}

open Toda.Channel Toda.Well
open Toda.Sector (Sectorial graph Floor bounded_perturbation halfStrip)
open Toda.Generation (CZero)
variable [SecondCountableTopology F] {ι : Type} [Fintype ι] {m : ι → ℝ}
  {P : E →ₗ.[ℂ] E} {v α : ℝ}

theorem determinant_order (h : Ideals B L J w) (C : ι → Channels)
    (fac : Factorizes m (transmission ∘ C) (delta B L J)) (s : physical m z)
    (b : -z ∈ B.resolventSet) :
    meromorphicOrderAt (delta B L J) z =
      ∑ i, meromorphicOrderAt (transmission (C i)) (momentum (m i) z) :=
  Toda.Fred.physical_order (X := transmission ∘ C) (fun i => level_hypotheses (C i))
    fac s (h.analytic b)

theorem spectrum_nonnegative (p : IsSelfAdjoint P) (lb : Floor P 0)
    (r : Realizes (graph P) B) {V : ℝ → E →L[ℂ] E} (j : CZero (graph P) V)
    (q : Realizes (Riesz.shifted (graph P) L J) A)
    (h : Ideals B L J w) (C : ∀ i, Family (m i))
    (fac : Factorizes m (fun i => transmission (channels (C i))) (delta B L J)) :
    (-A).spectrum ⊆ positiveRay := by
  intro x hx
  by_contra hz
  have n := determinant_nonzero (X := fun i => transmission (channels (C i)))
    (fun i => level_hypotheses _) (fun i => bounded_level (C i)) fac hz
  have a := (regular r q h (vacuum_resolvent p lb r j hz)).mp n
  have e := LinearPMap.mem_resolventSet_neg_iff.mpr a
  rw [neg_neg] at e
  exact ((LinearPMap.mem_spectrum_iff _ _).mp hx) e

theorem spectral_support (r : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
    (h : Ideals B L J w) (C : ∀ i, Family (m i))
    (fac : Factorizes m (fun i => transmission (channels (C i))) (delta B L J))
    (hm : ∀ i, 0 < m i) (s : physical m z) (b : -z ∈ B.resolventSet)
    (hz : z ∈ (-A).spectrum) :
    (∃ x : A.domain, (x : E) ≠ 0 ∧ A x = (-z) • (x : E)) ∧
    ∃ i, ∃ a : ℝ, 0 < a ∧ a ≤ 1 ∧ z = ↑((m i)^2*(1-a^2) : ℝ) ∧
      0 < meromorphicOrderAt (transmission (channels (C i))) (-I * ↑(m i*a)) := by
  have n : delta B L J z = 0 := by
    by_contra ne
    have e := LinearPMap.mem_resolventSet_neg_iff.mpr ((regular r q h b).mp ne)
    rw [neg_neg] at e
    exact ((LinearPMap.mem_spectrum_iff _ _).mp hz) e
  exact ⟨(zero_iff r q h b).mp n,zero_support (X := fun i => transmission (channels (C i)))
    (fun i => level_hypotheses _) (fun i => bounded_level (C i)) fac hm s (h.analytic b) n⟩

variable [SecondCountableTopology E]

/-- The ideal conditions can be tested at any free resolvent point. The comparison
of the two resolvents is then trace class everywhere on their common domain. -/
theorem heat_count (s : Sectorial A α v) (r : Sectorial B α v)
    (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
    {U V : ℝ → E →L[ℂ] E} (u : CZero (Riesz.shifted G L J) U) (j : CZero G V)
    (h : Ideals B L J w) (C : ι → Channels)
    (fac : Factorizes m (transmission ∘ C) (delta B L J)) {t : ℝ} (ht : 0 < t) :
    Schatten.HasTrace (U t - V t) (∑ i, contribution (m i) t (C i)) := by
  let x := ((α - 1 : ℝ) : ℂ)
  have y : x ∉ halfStrip α v := fun hy => (sub_lt_self α zero_lt_one).not_ge
    (by simpa only [x,ofReal_re] using hy.1)
  have a := (s.inverse x y).1
  have b := (r.inverse x y).1
  exact net_count s r a b (resolvent_trace p q h b a).singular q u p j C fac
    (log_identity p q h m) ht

/-- Construct the generators and both semigroups for a bounded perturbation.
Rational channels give the phase integral. Bounded real roots give the signed
sum of wells and exclude nonreal and negative spectrum. -/
theorem net_theorem (p : IsSelfAdjoint P) (lb : Floor P 0) (bd : ‖J.comp L‖ ≤ v)
    (hm : ∀ i, 0 < m i) :
    ∃ (A B : E →ₗ.[ℂ] E) (U V : ℝ → E →L[ℂ] E),
      Realizes (Riesz.shifted (graph P) L J) A ∧ Realizes (graph P) B ∧
      CZero (Riesz.shifted (graph P) L J) U ∧ CZero (graph P) V ∧
      ∀ w : ℂ, Ideals B L J w →
      (∀ C : ι → Channels, Factorizes m (transmission ∘ C) (delta B L J) →
        ∀ t : ℝ, 0 < t → Schatten.HasTrace (U t - V t)
          (∑ i, contribution (m i) t (C i))) ∧
      (∀ C : ∀ i, Family (m i),
        Factorizes m (fun i => transmission (channels (C i))) (delta B L J) →
        (-A).spectrum ⊆ positiveRay ∧ ∀ t : ℝ, 0 < t →
          Schatten.HasTrace (U t - V t) (↑(∑ i, sumErf (m i) t (level (m i) (C i))) : ℂ) ∧
          Schatten.trace (U t - V t) = weightedWells m C t) := by
  obtain ⟨A,U,f,u,s,_⟩ := bounded_perturbation p le_rfl lb (J.comp L) bd
  have hv := (norm_nonneg _).trans bd
  obtain ⟨B,V,g,j,r,_⟩ := bounded_perturbation p le_rfl lb 0
    (by simpa using hv : ‖(0 : E →L[ℂ] E)‖ ≤ v)
  simp only [zero_apply,sub_zero] at g j
  refine ⟨A,B,U,V,f,g,u,j,fun w h => ⟨fun C fac _ ht =>
    heat_count s r g f u j h C fac ht,fun C fac => ⟨?_,?_⟩⟩⟩
  · exact Toda.Fred.spectrum_nonnegative p lb g j f h C fac
  intro t ht
  have k := heat_count s r g f u j h (fun i => channels (C i)) (m := m) fac ht
  have e : (∑ i, contribution (m i) t (channels (C i))) =
      (↑(∑ i, sumErf (m i) t (level (m i) (C i))) : ℂ) := by
    rw [ofReal_sum]
    exact Finset.sum_congr rfl fun i _ => contribution_erf (hm i) (C i) ht
  rw [e] at k
  exact ⟨k,k.value.trans (sum_wells hm C ht)⟩

end Toda.Fred
