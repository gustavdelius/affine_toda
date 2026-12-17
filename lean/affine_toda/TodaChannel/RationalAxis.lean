module

public import TodaChannel.Rational

/-! Regularity at the threshold and parity of the continuum density. -/
@[expose] public section
noncomputable section
namespace Toda.Channel
open Complex

variable {X : ℂ → ℂ}

theorem level_axis (h : RationalLevel X) (k : ℝ) :
    meromorphicOrderAt X (k : ℂ) = 0 ∧ DifferentiableAt ℂ X (k : ℂ) ∧ X k ≠ 0 := by
  obtain ⟨S,n,g⟩ := h.factors
  have v := order_regular g h (k : ℂ) (ofReal_im k)
  have u : (k : ℂ) ∉ S := fun m => (g.1 _).mp m v
  have d := factor_deriv g k u
  exact ⟨by rw [factor_order g,v,WithTop.coe_zero],d.1,d.2.1⟩

theorem level_even (h : RationalLevel X) (k : ℝ) :
    logDeriv X (-(k : ℂ)) = logDeriv X k := by
  obtain ⟨B,o,pos,_,_,e⟩ := expansion h
  have g (b : ℂ) (hb : b ∈ B) : (k : ℂ)^2+b^2 ≠ 0 := by
    intro v
    have q : (k : ℂ)^2 = (I*b)^2 := by
      rw [mul_pow,I_sq,neg_one_mul]
      exact eq_neg_of_add_eq_zero_left v
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp q with p|p
    · have i := congrArg Complex.im p
      simp [(pos b hb).ne] at i
    · have i := congrArg Complex.im p
      simp [(pos b hb).ne'] at i
  rw [(e (-(k : ℂ)) (fun b hb => by rw [neg_sq]; exact g b hb)).2.2,(e _ g).2.2]
  simp only [neg_sq]

end Toda.Channel
