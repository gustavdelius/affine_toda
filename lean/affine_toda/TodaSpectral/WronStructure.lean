module

public import TodaSpectral.Wronskian
public import Mathlib.Tactic.LinearCombination

/-! Nonresonant Wronskian matrix entries for Hirota solutions.
Clear finite exponential denominators before separating frequencies.
This avoids using an infinite expansion of a rational function. -/
@[expose] public section
noncomputable section
namespace Toda.Wronskian
open Complex Filter Topology

private theorem der_exp (z c : ℂ) (x : ℝ) :
    HasDerivAt (fun t : ℝ => c * exp (z*t)) (c*z*exp (z*x)) x := by
  have h : HasDerivAt (fun t : ℝ => z*t) z x := by
    simpa using ((hasDerivAt_id' x).ofReal_comp.const_mul z)
  convert h.cexp.const_mul c using 1
  ring

/-- Separate one frequency by eliminating the others one at a time using
the differential operators D - ωⱼ. Equality on an open half-line suffices. -/
theorem separate {J : Type*} (s : Finset J) (ω : J → ℂ) (z : ℂ) (t : ℝ)
    (a : ℂ) (c : J → ℂ) (hne : ∀ j ∈ s, z ≠ ω j)
    (eq : ∀ x : ℝ, t < x →
      a*exp (z*x) + ∑ j ∈ s, c j*exp (ω j*x) = 0) : a = 0 := by
  classical
  induction s using Finset.induction_on generalizing a c with
  | empty =>
    have h := eq (t+1) (lt_add_one t)
    simpa only [Finset.sum_empty, add_zero, mul_eq_zero, exp_ne_zero, or_false] using h
  | @insert j s hx ih =>
    have hder (x : ℝ) (ht : t < x) :
        a*z*exp (z*x) + ∑ i ∈ insert j s, c i*ω i*exp (ω i*x) = 0 := by
      have d := (der_exp z a x).add (HasDerivAt.fun_sum (u := insert j s)
        (fun i _ => der_exp (ω i) (c i) x))
      apply d.unique
      apply (hasDerivAt_const x (0 : ℂ)).congr_of_eventuallyEq
      filter_upwards [lt_mem_nhds ht] with y hy
      exact eq y hy
    have g : a*(z-ω j) = 0 := by
      apply ih _ (fun i => c i*(ω i-ω j)) (fun i hi => hne i (Finset.mem_insert_of_mem hi))
      intro x ht
      have e := congrArg₂ (· - ·) (hder x ht) (congrArg (ω j * ·) (eq x ht))
      rw [mul_zero, sub_zero, Finset.sum_insert hx, Finset.sum_insert hx,
        mul_add, mul_add, Finset.mul_sum] at e
      have r : ∑ i ∈ s, c i*(ω i-ω j)*exp (ω i*x) =
          (∑ i ∈ s, c i*ω i*exp (ω i*x)) - ∑ i ∈ s, ω j*(c i*exp (ω i*x)) := by
        rw [← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl
        intro i _
        ring
      rw [r]
      linear_combination e
    exact (mul_eq_zero.mp g).resolve_right (sub_ne_zero.mpr (hne j (Finset.mem_insert_self _ _)))

/-- A representation after clearing denominators in the Wronskian.
p and q contain the distinct real frequencies of numerator and denominator. -/
structure Cleared (f : ℝ → ℂ) (δ : ℂ) where
  p : Finset ℝ
  q : Finset ℝ
  n : ℝ → ℂ
  d : ℝ → ℂ
  t : ℝ
  nontrivial : ∃ r ∈ q, d r ≠ 0
  identity : ∀ x : ℝ, t < x →
    f x * (∑ r ∈ q, d r*exp (r*(x:ℂ))) =
    exp (δ*x) * ∑ r ∈ p, n r*exp (r*(x:ℂ))

theorem vanish {f : ℝ → ℂ} {δ : ℂ} (h : Cleared f δ) (hc : ∀ x y, f x = f y)
    (hne : ∀ r ∈ h.q, ∀ s ∈ h.p, (r:ℂ) ≠ δ+s) (x : ℝ) : f x = 0 := by
  obtain ⟨r,hr,hd⟩ := h.nontrivial
  let ω : ℝ ⊕ ℝ → ℂ := Sum.elim (fun u => (u : ℂ)) (fun v => δ+v)
  let c : ℝ ⊕ ℝ → ℂ := Sum.elim (fun u => f x*h.d u) (fun v => -h.n v)
  have e : f x*h.d r = 0 := by
    apply separate ((h.q.erase r).disjSum h.p) ω r h.t _ c
    · intro j hj
      rcases Finset.mem_disjSum.mp hj with ⟨u,hu,rfl⟩ | ⟨v,hv,rfl⟩
      · exact ofReal_injective.ne (Finset.mem_erase.mp hu).1.symm
      · exact hne r hr v hv
    intro y hy
    have eq := h.identity y hy
    rw [hc y x, Finset.mul_sum, Finset.mul_sum, ← Finset.add_sum_erase _ _ hr] at eq
    rw [Finset.sum_disjSum, ← add_assoc]
    simp only [ω, c, Sum.elim_inl, Sum.elim_inr, neg_mul, Finset.sum_neg_distrib,
      ← sub_eq_add_neg, sub_eq_zero, mul_assoc, add_mul, exp_add]
    simpa only [mul_assoc, mul_left_comm] using eq
  exact (mul_eq_zero.mp e).resolve_right hd

variable {ι : Type*} [Fintype ι] {V : Potential ι} {u v : Wave ι} {z κ τ A : ℂ}
  {a b : ι → ℂ}

/-- The equal-rate block in thm-hirota-factorization (1). -/
theorem equal_rate (hs : ∀ x i j, V x i j = V x j i)
    (hu : Solves V z u) (hv : Solves V z v)
    (tu : Tail atTop u κ A a) (tv : Tail atTop v (-κ) 1 b) (x : ℝ) :
    W u v x = (-2*κ*A) * ∑ i, a i*b i := by
  simpa only [mul_one] using from_tail hs hu hv tu tv x

/-- Off-diagonal block at unequal rates with non-real difference. -/
theorem unequal_rate (hs : ∀ x i j, V x i j = V x j i)
    (hu : Solves V z u) (hv : Solves V z v)
    (h : Cleared (W u v) (κ-τ)) (hne : κ.im ≠ τ.im) (x : ℝ) : W u v x = 0 := by
  apply vanish h (constant hs hu hv) _ x
  intro r _ s _ eq
  have e := congrArg Complex.im eq
  simp only [ofReal_im, add_im, sub_im, add_zero] at e
  exact hne (sub_eq_zero.mp e.symm)

/-- A non-real spectral parameter separates the imaginary parts of distinct
decay rates. No choice of square-root branch enters this argument. -/
theorem frequency_gap {m n : ℝ} (hz : z.im ≠ 0)
    (hκ : κ^2 = (m:ℂ) - z) (hτ : τ^2 = (n:ℂ) - z) (hne : κ ≠ τ) :
    κ.im ≠ τ.im := by
  intro e
  have l := congrArg Complex.im hκ
  have r := congrArg Complex.im hτ
  simp only [pow_two, mul_im, sub_im, ofReal_im, zero_sub, e] at l r
  have nz : τ.im ≠ 0 := by
    intro h
    apply hz
    simpa [h] using r.symm
  apply hne
  apply Complex.ext _ e
  apply mul_right_cancel₀ nz
  linear_combination (l-r)/2

/-- Wronskian formula for a pair of channels at a non-real parameter.
m and n denote squared masses. Distinct rates require orthogonal channels
and finite exponential numerator and denominator data. -/
theorem hirota_entry {m n : ℝ} (hz : z.im ≠ 0)
    (hκ : κ^2 = (m:ℂ)-z) (hτ : τ^2 = (n:ℂ)-z)
    (hs : ∀ x i j, V x i j = V x j i) (hu : Solves V z u) (hv : Solves V z v)
    (tu : Tail atTop u κ A a) (tv : Tail atTop v (-τ) 1 b)
    (orth : κ ≠ τ → ∑ i, a i*b i = 0)
    (h : κ ≠ τ → Cleared (W u v) (κ-τ)) (x : ℝ) :
    W u v x = (-2*κ*A) * ∑ i, a i*b i := by
  by_cases he : κ = τ
  · subst τ
    exact equal_rate hs hu hv tu tv x
  · rw [orth he, mul_zero]
    exact unequal_rate hs hu hv (h he) (frequency_gap hz hκ hτ he) x

end Toda.Wronskian
