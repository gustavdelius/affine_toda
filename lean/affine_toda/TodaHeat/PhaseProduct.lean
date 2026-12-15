module

public import TodaHeat.PhaseLog
public import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap

/-! Grouping the momentum integrals over a finite set of equal masses.
The product allows repeated, opposite and vanishing roots. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open MeasureTheory Set Real Filter
open Complex (I)
variable {ι : Type*} {k t : ℝ}

def continuum (M t : ℝ) (X : ℝ → ℂ) (k : ℝ) : ℂ :=
  (exp (-t*(M^2+k^2)) : ℂ) * logDeriv X k / (π * I)

theorem regular (a : ℝ) (hk : 0 < k) :
    well a k ≠ 0 ∧ DifferentiableAt ℝ (well a) k := by
  have n : I * k - (a:ℂ) ≠ 0 := by
    intro h
    exact hk.ne' (by simpa using congrArg Complex.im h)
  have d : I * k + (a:ℂ) ≠ 0 := by
    intro h
    exact hk.ne' (by simpa using congrArg Complex.im h)
  have e : HasDerivAt (fun x : ℝ => I * x) I k := by
    simpa using ((hasDerivAt_id' k).ofReal_comp.const_mul I)
  exact ⟨div_ne_zero n d, (e.sub_const (a:ℂ)).differentiableAt.div
    (e.add_const (a:ℂ)).differentiableAt d⟩

theorem continuum_eq (M t : ℝ) (s : Finset ι) (a : ι → ℝ) (hk : 0 < k) :
    continuum M t (fun u => ∏ i ∈ s, well (a i) u) k =
      (↑(∑ i ∈ s, density M (a i) t k) : ℂ) := by
  rw [continuum,logDeriv_fun_prod (f := fun i => well (a i))
    (fun i _ => (regular (a i) hk).1) (fun i _ => (regular (a i) hk).2),
    Finset.mul_sum,Finset.sum_div,Complex.ofReal_sum]
  exact Finset.sum_congr rfl fun i _ => (log_density M (a i) t hk).symm

theorem product (M : ℝ) (s : Finset ι) (a : ι → ℝ) (ht : 0 < t) :
    IntegrableOn (continuum M t (fun u => ∏ i ∈ s, well (a i) u)) (Ioi 0) ∧
    (↑(∑ i ∈ s, atom M (a i) t) : ℂ) +
      (∫ k in Ioi (0:ℝ), continuum M t (fun u => ∏ i ∈ s, well (a i) u) k) =
      (↑(∑ i ∈ s, Gauss.term M (a i) t) : ℂ) := by
  have i : ∀ j ∈ s, Integrable (density M (a j) t) (volume.restrict (Ioi 0)) :=
    fun j _ => (signed M (a j) ht).1
  have eq : continuum M t (fun u => ∏ j ∈ s, well (a j) u) =ᵐ[volume.restrict (Ioi 0)]
      fun k => (↑(∑ j ∈ s, density M (a j) t k) : ℂ) := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with k hk
    exact continuum_eq M t s a hk
  refine ⟨(Integrable.ofReal (𝕜 := ℂ) (integrable_finsetSum s i)).congr eq.symm,?_⟩
  rw [integral_congr_ae eq,integral_complex_ofReal,integral_finsetSum s i,
    ← Complex.ofReal_add,← Finset.sum_add_distrib]
  exact congrArg Complex.ofReal (Finset.sum_congr rfl fun j _ => (signed M (a j) ht).2)

end Toda.Phase
