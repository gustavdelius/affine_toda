module

public import TodaSpectral.WronStructure
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.Tactic.FieldSimp

/-! Finite sums of exponentials of real frequencies and their quotients
on a right half-line. Repeated frequencies are combined before taking limits. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Complex Filter Topology

def Poly (f : ℝ → ℂ) : Prop :=
  ∃ (s : Finset ℝ) (c : ℝ → ℂ), ∀ x : ℝ, f x = ∑ r ∈ s, c r * exp (r*(x:ℂ))

theorem collect {I : Type*} (s : Finset I) (r : I → ℝ) (c : I → ℂ) :
    Poly (fun x => ∑ i ∈ s, c i * exp (r i*(x:ℂ))) := by
  classical
  refine ⟨s.image r, fun t => ∑ i ∈ s with r i = t, c i, fun x => ?_⟩
  dsimp only
  rw [← Finset.sum_fiberwise_of_maps_to (fun i => Finset.mem_image_of_mem r (s := s) (a := i))]
  refine Finset.sum_congr rfl fun t _ => ?_
  rw [Finset.sum_mul]
  exact Finset.sum_congr rfl fun i hi => by rw [(Finset.mem_filter.mp hi).2]

theorem constant (c : ℂ) : Poly (fun _ => c) :=
  ⟨{0}, fun _ => c, fun x => by simp⟩

theorem basic (r : ℝ) (ξ : ℂ) : Poly (fun x => exp (r*(x:ℂ) + ξ)) :=
  ⟨{r}, fun _ => exp ξ, fun x => by simp [exp_add, mul_comm]⟩

variable {f g : ℝ → ℂ}

theorem add (a : Poly f) (b : Poly g) : Poly (fun x => f x + g x) := by
  obtain ⟨s,c,h⟩ := a
  obtain ⟨t,d,k⟩ := b
  simpa only [Finset.sum_disjSum, Sum.elim_inl, Sum.elim_inr, id_eq, ← h, ← k] using
    collect (s.disjSum t) (Sum.elim id id) (Sum.elim c d)

theorem mul (a : Poly f) (b : Poly g) : Poly (fun x => f x * g x) := by
  obtain ⟨s,c,h⟩ := a
  obtain ⟨t,d,k⟩ := b
  convert collect (s ×ˢ t) (fun p => p.1 + p.2) (fun p => c p.1 * d p.2) using 1
  funext x
  rw [h,k,Finset.sum_product, Finset.sum_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => by rw [ofReal_add, add_mul, exp_add, mul_mul_mul_comm]

theorem sub (a : Poly f) (b : Poly g) : Poly (fun x => f x - g x) := by
  simpa only [neg_one_mul, sub_eq_add_neg] using add a (mul (constant (-1)) b)

theorem term (c : ℂ) (r x : ℝ) :
    HasDerivAt (fun t : ℝ => c * exp (r*(t:ℂ))) (c*r*exp (r*(x:ℂ))) x := by
  have e : HasDerivAt (fun t : ℝ => (r:ℂ)*t) (r:ℂ) x := by
    simpa using (hasDerivAt_id' x).ofReal_comp.const_mul (r:ℂ)
  convert e.cexp.const_mul c using 1
  ring

theorem derivative (a : Poly f) : Poly (deriv f) ∧ Differentiable ℝ f := by
  obtain ⟨s,c,h⟩ := a
  have d (x : ℝ) : HasDerivAt f (∑ r ∈ s, c r * r * exp (r*(x:ℂ))) x :=
    (HasDerivAt.fun_sum (u := s) (fun i _ => term (c i) i x)).congr_of_eventuallyEq
      (Eventually.of_forall h)
  exact ⟨⟨s,fun r => c r * r, fun x => (d x).deriv⟩,fun x => (d x).differentiableAt⟩

def RationalExp (y : ℝ → ℂ) : Prop :=
  ∃ a b, Poly a ∧ Poly b ∧ (∀ᶠ x in atTop, b x ≠ 0) ∧ y =ᶠ[atTop] (fun x => a x / b x)

theorem rational (a : Poly f) : RationalExp f := by
  refine ⟨f,fun _ => 1,a,constant 1,Eventually.of_forall (fun _ => one_ne_zero),?_⟩
  exact Eventually.of_forall fun x => (div_one _).symm

theorem rat_mul (a : RationalExp f) (b : RationalExp g) :
    RationalExp (fun x => f x * g x) := by
  obtain ⟨m,n,l,r,h,v⟩ := a
  obtain ⟨p,q,j,k,t,w⟩ := b
  refine ⟨_,_,mul l j,mul r k,(h.and t).mono (fun _ h => mul_ne_zero h.1 h.2),?_⟩
  filter_upwards [v,w] with x hx hy
  exact (congrArg₂ (· * ·) hx hy).trans (div_mul_div_comm _ _ _ _)

theorem rat_add (a : RationalExp f) (b : RationalExp g) :
    RationalExp (fun x => f x + g x) := by
  obtain ⟨m,n,l,r,h,v⟩ := a
  obtain ⟨p,q,j,k,t,w⟩ := b
  refine ⟨_,_,add (mul l k) (mul j r),mul r k,(h.and t).mono (fun _ h => mul_ne_zero h.1 h.2),?_⟩
  filter_upwards [v,w,h,t] with x hx hy hn hq
  rw [hx,hy]
  field_simp

theorem rat_sub (a : RationalExp f) (b : RationalExp g) :
    RationalExp (fun x => f x - g x) := by
  simpa only [neg_one_mul,sub_eq_add_neg] using rat_add a (rat_mul (rational (constant (-1))) b)

theorem rat_sum {I : Type*} (s : Finset I) (u : I → ℝ → ℂ)
    (h : ∀ i, RationalExp (u i)) : RationalExp (fun x => ∑ i ∈ s, u i x) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa only [Finset.sum_empty] using rational (constant 0)
  | @insert i s hi ih => simpa only [Finset.sum_insert hi] using rat_add (h i) ih

theorem rat_deriv (a : RationalExp f) : RationalExp (deriv f) := by
  obtain ⟨m,n,l,r,h,v⟩ := a
  obtain ⟨dl,cl⟩ := derivative l
  obtain ⟨dr,cr⟩ := derivative r
  refine ⟨_,_,sub (mul dl r) (mul l dr),mul r r,h.mono (fun _ t => mul_ne_zero t t),?_⟩
  obtain ⟨t,ht⟩ := eventually_atTop.mp v
  filter_upwards [eventually_gt_atTop t,h] with x hx hn
  have e : f =ᶠ[𝓝 x] (fun y => m y / n y) :=
    by filter_upwards [lt_mem_nhds hx] with y hy using ht y (le_of_lt hy)
  rw [e.deriv_eq]
  exact ((cl x).hasDerivAt.fun_div (cr x).hasDerivAt hn).deriv.trans (by rw [sq])

end Toda.Jost
