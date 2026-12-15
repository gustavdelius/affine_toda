module

public import TodaChannel.Level

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

variable {X : ℂ → ℂ} (D : Divisor X)

def lower (D : Divisor X) := D.roots.image (fun b => -I*b)

theorem lower_iff (ζ : ℂ) :
    ζ ∈ lower D ↔ ζ.im < 0 ∧ meromorphicOrderAt X ζ ≠ 0 := by
  constructor
  · intro h
    obtain ⟨b,hb,rfl⟩ := Finset.mem_image.mp h
    exact ⟨by simpa using D.pos b hb,((D.support b).mp hb).2⟩
  · intro h
    have e : -I*(I*ζ) = ζ := by simp [← mul_assoc]
    refine Finset.mem_image.mpr ⟨I*ζ,(D.support _).mpr ⟨?_,?_⟩,e⟩
    · simpa using h.1
    · rw [e]
      exact h.2

theorem lower_order (ζ : ℂ) :
    meromorphicOrderAt X ζ = ↑(D.ord (I*ζ)) := by
  rw [← D.order]
  simp [← mul_assoc]

theorem level_expression (M t : ℝ) : evaluated M t D =
    (∑ ζ ∈ lower D, (D.ord (I*ζ):ℂ) * exp (-(t:ℂ)*((M:ℂ)^2+ζ^2))) +
    (Real.pi * I : ℂ)⁻¹ * ∫ k : ℝ in Ioi 0,
      exp (-(t:ℂ)*((M:ℂ)^2+(k:ℂ)^2)) * logDeriv X k := by
  rw [evaluated,discrete,lower,Finset.sum_image (mul_right_injective₀ (neg_ne_zero.mpr I_ne_zero)).injOn]
  congr 1
  · refine Finset.sum_congr rfl fun b _ => ?_
    rw [signed_energy,show I*(-I*b) = b by simp [← mul_assoc]]
    rfl
  · simp only [continuum,weight,wave,ofReal_add,ofReal_pow]

end Toda.Channel
