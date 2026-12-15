module

public import TodaChannel.RationalPoly

/-! Group rational channels at a fixed mass, allowing common factors to cancel. -/
@[expose] public section
noncomputable section
namespace Toda.Channel
open Polynomial Filter Topology
variable {ι : Type*}

theorem reduced_product (p : ι → RatFunc ℂ) (s : Finset ι) :
    ∀ᶠ k in cofinite, reduced (∏ i ∈ s, p i) k = ∏ i ∈ s, reduced (p i) k := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [reduced]
  | @insert i t hi ih =>
    filter_upwards [ih,eventually_eval_ne_zero_cofinite (p i).denom_ne_zero,
      eventually_eval_ne_zero_cofinite (∏ j ∈ t, p j).denom_ne_zero] with k e f g
    rw [Finset.prod_insert hi,Finset.prod_insert hi,← e]
    exact RatFunc.eval_mul (RingHom.id ℂ) k (x := p i) (y := ∏ j ∈ t, p j) f g

variable [Fintype ι]

theorem product_level (p : ι → RatFunc ℂ) (σ : Equiv.Perm ι)
    (recip : ∀ i, ∀ᶠ k in cofinite, reduced (p i) k * reduced (p (σ i)) (-k) = 1)
    (reg : ∀ k : ℝ, k ≠ 0 → meromorphicOrderAt (reduced (∏ i, p i)) (k : ℂ) = 0) :
    RationalLevel (reduced (∏ i, p i)) := by
  have d := reduced_product p Finset.univ
  have v : ∀ᶠ k in cofinite, ∀ i, reduced (p i) k * reduced (p (σ i)) (-k) = 1 :=
    eventually_all.mpr recip
  have n : Tendsto (fun k : ℂ => -k) cofinite cofinite :=
    (show Function.Injective (fun k : ℂ => -k) from neg_injective).tendsto_cofinite
  have e : ∀ᶠ k in cofinite,
      reduced (∏ i, p i) k * reduced (∏ i, p i) (-k) = 1 := by
    filter_upwards [d,n.eventually d,v] with k a b hv
    rw [a,b,← Equiv.prod_comp σ (fun i => reduced (p i) (-k)),← Finset.prod_mul_distrib]
    exact Finset.prod_eq_one fun i _ => hv i
  have hp : ∏ i, p i ≠ 0 := by
    intro hz
    obtain ⟨k,hk⟩ := e.exists
    simp [hz,reduced] at hk
  exact ⟨reduced_factors hp,fun z => e.filter_mono (nhdsNE_le_cofinite z),reg⟩

end Toda.Channel
