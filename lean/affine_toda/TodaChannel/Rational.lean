module

public import TodaChannel.RationalBase

/-! Pair lower and upper half-plane orders after all cancellations at a mass level. -/
@[expose] public section
noncomputable section
namespace Toda.Channel
open Complex

variable {X : ℂ → ℂ} {S : Finset ℂ} {n : ℂ → ℤ}

def lowerRoots (S : Finset ℂ) : Finset ℂ :=
  (S.filter fun z => z.im < 0).image (fun z => I*z)

theorem mem_lowerRoots {b : ℂ} : b ∈ lowerRoots S ↔ 0 < b.re ∧ -I*b ∈ S := by
  rw [lowerRoots,Finset.mem_image]
  constructor
  · rintro ⟨z,hz,rfl⟩
    obtain ⟨hs,hi⟩ := Finset.mem_filter.mp hz
    simp [← mul_assoc,I_mul_I,hs,hi]
  · rintro ⟨hp,h⟩
    exact ⟨-I*b,Finset.mem_filter.mpr ⟨h,by simp [hp]⟩,by simp [← mul_assoc]⟩

theorem lower_parts (h : Factored X S n) (l : RationalLevel X) :
    S.filter (fun z => z.im < 0) = (lowerRoots S).image (fun b => -I*b) ∧
    S.filter (fun z => ¬ z.im < 0) = (lowerRoots S).image (fun b => I*b) := by
  have r (k : ℂ) : -k ∈ S ↔ k ∈ S := by
    simp only [h.1,order_reflect h l.reciprocal,neg_ne_zero]
  constructor
  · ext z
    rw [Finset.mem_filter,Finset.mem_image]
    constructor
    · rintro ⟨hz,hi⟩
      exact ⟨I*z,mem_lowerRoots.mpr ⟨by simp [hi],by simp [← mul_assoc,hz]⟩,
        by simp [← mul_assoc]⟩
    · rintro ⟨b,hb,rfl⟩
      obtain ⟨hp,hs⟩ := mem_lowerRoots.mp hb
      exact ⟨hs,by simp [hp]⟩
  · ext z
    rw [Finset.mem_filter,Finset.mem_image]
    constructor
    · rintro ⟨hz,hi⟩
      have hp : 0 < z.im := lt_of_le_of_ne (not_lt.mp hi)
        (fun e => (h.1 z).mp hz (order_regular h l z e.symm))
      exact ⟨-I*z,mem_lowerRoots.mpr ⟨by simp [hp],by simpa [← mul_assoc] using (r z).mpr hz⟩,
        by simp [← mul_assoc]⟩
    · rintro ⟨b,hb,rfl⟩
      obtain ⟨hp,hs⟩ := mem_lowerRoots.mp hb
      exact ⟨(r _).mp (by simpa only [neg_mul] using hs),by simp [hp.le]⟩

theorem pair_quotient {k b : ℂ} (hk : k^2+b^2 ≠ 0) :
    1 / (k - -I*b) - 1 / (k - I*b) = -2*I*b/(k^2+b^2) := by
  have e : (k - -I*b)*(k-I*b) = k^2+b^2 := by
    rw [show (k - -I*b)*(k-I*b) = k^2-(I*b)^2 by ring,mul_pow,I_sq]
    ring
  obtain ⟨p,q⟩ := mul_ne_zero_iff.mp (e.symm ▸ hk : (k - -I*b)*(k-I*b) ≠ 0)
  rw [div_sub_div _ _ p q,e]
  ring

theorem expansion (h : RationalLevel X) :
    ∃ (B : Finset ℂ) (o : ℂ → ℤ), (∀ b ∈ B, 0 < b.re) ∧
      (∀ b : ℂ, b ∈ B ↔ 0 < b.re ∧ meromorphicOrderAt X (-I*b) ≠ 0) ∧
      (∀ b : ℂ, meromorphicOrderAt X (-I*b) = ↑(o b)) ∧
      ∀ k : ℂ, (∀ b ∈ B, k^2 + b^2 ≠ 0) →
        DifferentiableAt ℂ X k ∧ X k ≠ 0 ∧
        logDeriv X k = ∑ b ∈ B, (o b : ℂ) * (-2*I*b/(k^2+b^2)) := by
  obtain ⟨S,n,g⟩ := h.factors
  refine ⟨lowerRoots S,fun b => n (-I*b),fun b hb => (mem_lowerRoots.mp hb).1,
    fun b => ?_,fun b => factor_order g _,?_⟩
  · rw [mem_lowerRoots,g.1,factor_order g,← WithTop.coe_zero,Ne,Ne,WithTop.coe_inj]
  intro k hk
  obtain ⟨L,U⟩ := lower_parts g h
  have out : k ∉ S := by
    intro v
    by_cases j : k.im < 0
    · have u : k ∈ S.filter (fun z => z.im < 0) := Finset.mem_filter.mpr ⟨v,j⟩
      rw [L] at u
      obtain ⟨b,hb,rfl⟩ := Finset.mem_image.mp u
      apply hk b hb
      rw [mul_pow,neg_sq,I_sq]
      ring
    · have u : k ∈ S.filter (fun z => ¬ z.im < 0) := Finset.mem_filter.mpr ⟨v,j⟩
      rw [U] at u
      obtain ⟨b,hb,rfl⟩ := Finset.mem_image.mp u
      apply hk b hb
      rw [mul_pow,I_sq]
      ring
  obtain ⟨d,hx,e⟩ := factor_deriv g k out
  refine ⟨d,hx,?_⟩
  rw [e,← Finset.sum_filter_add_sum_filter_not S (fun z => z.im < 0),L,U,
    Finset.sum_image (mul_right_injective₀ (neg_ne_zero.mpr I_ne_zero)).injOn,
    Finset.sum_image (mul_right_injective₀ I_ne_zero).injOn,← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun b hb => ?_
  have t : n (I*b) = -n (-I*b) := by rw [neg_mul,order_reflect g h.reciprocal,neg_neg]
  rw [t,Int.cast_neg,← pair_quotient (hk b hb)]
  ring

end Toda.Channel
