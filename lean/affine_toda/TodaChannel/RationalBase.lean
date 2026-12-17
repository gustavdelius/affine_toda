module

public import Mathlib.Analysis.Meromorphic.Order
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.Ring

/-! Rational functions at one mass, in reduced linear-factor form.
The product identity is an equality of germs on punctured neighbourhoods. -/
@[expose] public section
noncomputable section
namespace Toda.Channel
open Complex Filter Topology

def Factored (X : ℂ → ℂ) (S : Finset ℂ) (n : ℂ → ℤ) : Prop :=
  (∀ z, z ∈ S ↔ n z ≠ 0) ∧
  ∃ C : ℂ, C ≠ 0 ∧ X = fun k => C * ∏ z ∈ S, (k-z) ^ n z

structure RationalLevel (X : ℂ → ℂ) : Prop where
  factors : ∃ S n, Factored X S n
  reciprocal : ∀ z : ℂ, ∀ᶠ k in 𝓝[≠] z, X k * X (-k) = 1
  regular : ∀ k : ℝ, k ≠ 0 → meromorphicOrderAt X (k : ℂ) = 0

variable {X : ℂ → ℂ} {S : Finset ℂ} {n : ℂ → ℤ}

theorem factor_mero (h : Factored X S n) (k : ℂ) : MeromorphicAt X k := by
  obtain ⟨_,C,_,rfl⟩ := h
  fun_prop

theorem linear_order (k z : ℂ) (m : ℤ) :
    meromorphicOrderAt (fun x : ℂ => (x-z)^m) k =
      if k = z then (m : WithTop ℤ) else 0 := by
  by_cases e : k = z
  · subst z
    rw [ite_eq_left rfl]
    exact meromorphicOrderAt_zpow_id_sub_const
  have h : AnalyticAt ℂ (fun x : ℂ => (x-z)^m) k :=
    (analyticAt_id.sub analyticAt_const).zpow (sub_ne_zero.mpr e)
  rw [ite_eq_right e,h.meromorphicOrderAt_eq,h.analyticOrderAt_eq_zero.mpr
    (zpow_ne_zero _ (sub_ne_zero.mpr e))]
  simp

theorem factor_order (h : Factored X S n) (k : ℂ) :
    meromorphicOrderAt X k = ↑(n k) := by
  obtain ⟨supp,C,hC,rfl⟩ := h
  have g (z : ℂ) : MeromorphicAt (fun x : ℂ => (x-z)^n z) k := by fun_prop
  have p := MeromorphicAt.fun_prod (s := S) (F := fun z x : ℂ => (x-z)^n z)
    (fun z _ => g z)
  change meromorphicOrderAt ((fun _ : ℂ => C) * (fun x : ℂ => ∏ z ∈ S, (x-z)^n z)) k = _
  rw [meromorphicOrderAt_mul (MeromorphicAt.const C k) p,meromorphicOrderAt_const,ite_eq_right hC,
    zero_add,meromorphicOrderAt_fun_prod (f := fun z x : ℂ => (x-z)^n z) (fun z _ => g z)]
  simp only [linear_order]
  by_cases h : k ∈ S
  · simp [h]
  · have e : n k = 0 := by simpa [supp] using h
    simp [h,e]

theorem order_reflect (h : Factored X S n)
    (r : ∀ z : ℂ, ∀ᶠ k in 𝓝[≠] z, X k * X (-k) = 1) (k : ℂ) : n (-k) = -n k := by
  have a : AnalyticAt ℂ (fun x : ℂ => -x) k := by fun_prop
  have d : deriv (fun x : ℂ => -x) k ≠ 0 := by
    have d : HasDerivAt (fun x : ℂ => -x) (-1) k := (hasDerivAt_id' k).neg
    rw [d.deriv]
    exact neg_ne_zero.mpr one_ne_zero
  have e : meromorphicOrderAt (X * (X ∘ fun x : ℂ => -x)) k =
      meromorphicOrderAt (fun _ : ℂ => (1:ℂ)) k := meromorphicOrderAt_congr (r k)
  rw [meromorphicOrderAt_mul (factor_mero h k) ((factor_mero h (-k)).comp_analyticAt a),
    meromorphicOrderAt_comp_of_deriv_ne_zero a d,factor_order h,factor_order h,
    ← WithTop.coe_add,meromorphicOrderAt_const,ite_eq_right one_ne_zero,← WithTop.coe_zero,
    WithTop.coe_inj] at e
  exact eq_neg_of_add_eq_zero_left (add_comm _ _ |>.trans e)

theorem order_regular (h : Factored X S n) (l : RationalLevel X) (k : ℂ) (hk : k.im = 0) :
    n k = 0 := by
  by_cases e : k = 0
  · subst k
    have d := order_reflect h l.reciprocal 0
    rw [neg_zero] at d
    omega
  have v : (k.re : ℂ) = k := Complex.ext rfl (by simpa using hk.symm)
  have w := l.regular k.re (by intro g; apply e; rw [← v,g,ofReal_zero])
  rwa [v,factor_order h,← WithTop.coe_zero,WithTop.coe_inj] at w

theorem factor_deriv (h : Factored X S n) (k : ℂ) (hk : k ∉ S) :
    DifferentiableAt ℂ X k ∧ X k ≠ 0 ∧
    logDeriv X k = ∑ z ∈ S, (n z : ℂ) * (1 / (k-z)) := by
  obtain ⟨_,C,hC,rfl⟩ := h
  have e (z : ℂ) (hz : z ∈ S) : k-z ≠ 0 := sub_ne_zero.mpr (by rintro rfl; contradiction)
  have d (z : ℂ) : DifferentiableAt ℂ (fun x => x-z) k := by fun_prop
  have f (z : ℂ) (hz : z ∈ S) : DifferentiableAt ℂ (fun x => (x-z)^n z) k :=
    (d z).zpow (.inl (e z hz))
  have v (z : ℂ) (hz : z ∈ S) : (k-z)^n z ≠ 0 := zpow_ne_zero _ (e z hz)
  refine ⟨differentiableAt_const _ |>.mul (DifferentiableAt.fun_finsetProd
    (f := fun z x : ℂ => (x-z)^n z) f),mul_ne_zero hC (Finset.prod_ne_zero_iff.mpr v),?_⟩
  rw [logDeriv_const_mul k C hC,logDeriv_fun_prod (f := fun z x : ℂ => (x-z)^n z) v f]
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [logDeriv_fun_zpow (d z),logDeriv_apply,((hasDerivAt_id' k).sub_const z).deriv]

end Toda.Channel
