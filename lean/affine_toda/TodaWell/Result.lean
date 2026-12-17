module

public import TodaWell.Trace
public import TodaWell.Heat
public import TodaWell.SpectrumProduct

@[expose] public section
noncomputable section
namespace Toda.Well
open Filter Topology Complex MeasureTheory Set Toda.Channel

variable {a c t M : ℝ} {z b : ℂ}

open Toda.Sector (Floor R graph bounded_perturbation Sectorial halfStrip)
open Toda.Generation (Realizes CZero)
variable {ι : Type} [Fintype ι] {m : ι → ℝ} {d : ℂ → ℂ}
  {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [SecondCountableTopology E] [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {P : E →ₗ.[ℂ] E} {v : ℝ} {J : F →L[ℂ] E} {L : E →L[ℂ] F}

def weightedWells (m : ι → ℝ) (C : ∀ i, Family (m i)) (t : ℝ) : ℂ :=
  ∑ i, ∑ w ∈ widths (m i) (level (m i) (C i)),
    (order (m i) (level (m i) (C i)) w : ℂ) * relative (m i) (m i*w) t

theorem sum_wells (hm : ∀ i, 0 < m i) (C : ∀ i, Family (m i)) (ht : 0 < t) :
    (↑(∑ i, sumErf (m i) t (level (m i) (C i))) : ℂ) = weightedWells m C t := by
  rw [ofReal_sum]
  exact Finset.sum_congr rfl fun i _ => as_wells (hm i) (C i) ht

/-- Net count part 3. The vacuum and perturbed operators are -B and -A in the
chapter's sign convention. The heat identities use one trace-class comparison
and the logarithmic derivative. The spectrum uses only the product data. -/
theorem part_three (p : IsSelfAdjoint P) (lb : Floor P 0)
    (bd : ‖J.comp L‖ ≤ v) (hm : ∀ i, 0 < m i) (C : ∀ i, Family (m i))
    (fac : Factorizes m (fun i => transmission (channels (C i))) d) :
    ∃ (A B : E →ₗ.[ℂ] E) (U V : ℝ → E →L[ℂ] E),
      Realizes (Riesz.shifted (graph P) L J) A ∧ Realizes (graph P) B ∧
      CZero (Riesz.shifted (graph P) L J) U ∧ CZero (graph P) V ∧
      ((∀ z, physical m z → -z ∈ B.resolventSet →
        EigenProduct (L.comp ((R B z).comp J)) (d z)) → (-A).spectrum ⊆ positiveRay) ∧
      ∀ w : ℂ, w ∉ halfStrip (0-v) v → Summable (R B w - R A w).singularValue →
        LogIdentity m A B d → ∀ t : ℝ, 0 < t →
          Schatten.HasTrace (U t - V t) (↑(∑ i, sumErf (m i) t (level (m i) (C i))) : ℂ) ∧
          Schatten.trace (U t - V t) = weightedWells m C t := by
  obtain ⟨A,U,f,u,s,_⟩ := bounded_perturbation p le_rfl lb (J.comp L) bd
  have hv := (norm_nonneg _).trans bd
  obtain ⟨B,V,g,j,r,_⟩ := bounded_perturbation p le_rfl lb 0
    (by simpa using hv : ‖(0 : E →L[ℂ] E)‖ ≤ v)
  simp only [zero_apply,sub_zero] at g j
  refine ⟨A,B,U,V,f,g,u,j,product_spectrum p lb g j (L := L) (J := J) f C fac,?_⟩
  intro w hw h hd t ht
  have k := error_function s r (s.inverse w hw).1 (r.inverse w hw).1 h f u g j hm C fac hd ht
  exact ⟨k,k.value.trans (sum_wells hm C ht)⟩

end Toda.Well
