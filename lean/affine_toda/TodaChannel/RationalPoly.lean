module

public import TodaChannel.RationalBase
public import Mathlib.Analysis.Complex.Polynomial.Basic
public import Mathlib.FieldTheory.RatFunc.AsPolynomial
public import Mathlib.Algebra.Polynomial.RingDivision

/-! X1 as a rational function over the complex momentum field.
Evaluate only after cancellation in that field. -/
@[expose] public section
noncomputable section
namespace Toda.Channel
open Polynomial Filter Topology

def reduced (q : RatFunc ℂ) (k : ℂ) := q.eval (RingHom.id ℂ) k

theorem polynomial_factors (p : Polynomial ℂ) (S : Finset ℂ) (s : p.roots.toFinset ⊆ S)
    (k : ℂ) : p.eval k = p.leadingCoeff * ∏ z ∈ S, (k-z)^p.roots.count z := by
  rw [(IsAlgClosed.splits p).eval_eq_prod_roots,Finset.prod_multiset_map_count]
  congr 1
  refine Finset.prod_subset s fun z _ hz => ?_
  rw [Multiset.count_eq_zero.mpr (by simpa using hz),pow_zero]

theorem quotient_factors (p q : Polynomial ℂ) (hp : p ≠ 0) (hq : q ≠ 0)
    (e : IsCoprime p q) :
    Factored (fun k => p.eval k / q.eval k) (p.roots.toFinset ∪ q.roots.toFinset)
      (fun z => (p.roots.count z : ℤ) - q.roots.count z) := by
  have d (z : ℂ) : z ∉ p.roots ∨ z ∉ q.roots := by
    simpa only [mem_roots_iff_aeval_eq_zero hp,mem_roots_iff_aeval_eq_zero hq] using
      (aeval_ne_zero_of_isCoprime e z)
  constructor
  · intro z
    rw [Finset.mem_union,Multiset.mem_toFinset,Multiset.mem_toFinset]
    rcases d z with v|v
    · simp [v,and_comm]
    · simp [v,and_comm]
  refine ⟨p.leadingCoeff / q.leadingCoeff,div_ne_zero (leadingCoeff_ne_zero.mpr hp)
    (leadingCoeff_ne_zero.mpr hq),?_⟩
  funext k
  let S := p.roots.toFinset ∪ q.roots.toFinset
  rw [polynomial_factors p S Finset.subset_union_left,
    polynomial_factors q S Finset.subset_union_right,
    mul_div_mul_comm,← Finset.prod_div_distrib]
  congr 1
  refine Finset.prod_congr rfl fun z _ => ?_
  rcases d z with v|v
  · simp [Multiset.count_eq_zero.mpr v,zpow_neg]
  · simp [Multiset.count_eq_zero.mpr v]

theorem reduced_factors {q : RatFunc ℂ} (h : q ≠ 0) : ∃ S n, Factored (reduced q) S n := by
  have p := quotient_factors q.num q.denom (RatFunc.num_ne_zero h)
    q.denom_ne_zero q.isCoprime_num_denom
  exact ⟨_,_,p⟩

end Toda.Channel
