module

public import TodaResolvent.RieszRankOne

/-! A rank-one update with frequently invertible values admits a meromorphic inverse. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]

variable {A : ℂ → E →L[ℂ] E} {z : ℂ}

def Regular (A : ℂ → E →L[ℂ] E) (z : ℂ) : Prop :=
  (∀ᶠ w in 𝓝[≠] z, IsUnit (A w)) ∧ MeromorphicAt (fun w => Ring.inverse (A w)) z

omit [CompleteSpace E] in
theorem mer_product {H K : ℂ → E →L[ℂ] E} (h : MeromorphicAt H z) (k : MeromorphicAt K z) :
    MeromorphicAt (fun w => H w * K w) z := by
  obtain ⟨m,h⟩ := h
  obtain ⟨n,k⟩ := k
  refine ⟨m+n, ?_⟩
  convert h.mul k using 1
  funext w
  simp only [Pi.mul_apply,smul_mul_assoc,mul_smul_comm,pow_add,smul_smul]
  rw [mul_comm]

omit [CompleteSpace E] in
theorem mer_value {H : ℂ → E →L[ℂ] E} (h : MeromorphicAt H z)
    (u : E) (l : E →L[ℂ] ℂ) : MeromorphicAt (fun w => l (H w u)) z := by
  obtain ⟨m,h⟩ := h
  let f := l.comp (ContinuousLinearMap.apply ℂ E u)
  refine ⟨m, ?_⟩
  have e : (fun w => (w-z)^m • l (H w u)) = f ∘ (fun w => (w-z)^m • H w) := by
    funext w
    simp [f]
  rw [e]
  exact (f.analyticAt _).comp h

theorem regular_update (u : E) (l : E →L[ℂ] ℂ) (h : Regular A z)
    (g : ∃ᶠ w in 𝓝[≠] z, IsUnit (A w + l.smulRight u)) :
    Regular (fun w => A w + l.smulRight u) z := by
  let S := fun w => Ring.inverse (A w)
  have m : MeromorphicAt S z := h.2
  let D := fun w => 1 + l (S w u)
  have d : MeromorphicAt D z := (MeromorphicAt.const 1 z).add (mer_value m u l)
  have n : ∀ᶠ w in 𝓝[≠] z, D w ≠ 0 := by
    refine d.eventually_eq_zero_or_eventually_ne_zero.resolve_left ?_
    intro e
    obtain ⟨w,p,q,r⟩ := (g.and_eventually (h.1.and e)).exists
    exact update_ne u l q p r
  have a := (h.1.and n).mono fun _ hw => update_formula u l hw.1 hw.2
  refine ⟨a.mono fun _ hw => hw.1, ?_⟩
  have k := mer_product m (MeromorphicAt.const (l.smulRight u) z)
  have b := mer_product ((MeromorphicAt.const 1 z).sub (d.inv.smul k)) m
  exact b.congr (a.mono fun _ hw => hw.2.symm)

end Toda.Riesz
