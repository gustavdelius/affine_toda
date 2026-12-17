module

public import TodaWell.RootsFactor
public import TodaWell.Widths

/-! Return from momentum k to the book's dimensionless variable z = i k / M. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Complex Toda.Channel

variable {M : ℝ} {X : ℂ → ℂ}

def normalized (M : ℝ) (X : ℂ → ℂ) (z : ℂ) := X (-I*((M:ℂ)*z))

theorem normalized_change (X : ℂ → ℂ) (hm : 0 < M) (z : ℂ) :
    meromorphicOrderAt (normalized M X) z = meromorphicOrderAt X (-I*((M:ℂ)*z)) := by
  let g := fun u : ℂ => -I*((M:ℂ)*u)
  have a : AnalyticAt ℂ g z := by unfold g; fun_prop
  have d : deriv g z ≠ 0 := by
    have u : HasDerivAt g (-I*((M:ℂ)*1)) z :=
      ((hasDerivAt_id' _).const_mul (M:ℂ)).const_mul (-I)
    rw [u.deriv,mul_one]
    exact mul_ne_zero (neg_ne_zero.mpr I_ne_zero) (ofReal_ne_zero.mpr hm.ne')
  exact meromorphicOrderAt_comp_of_deriv_ne_zero (f := X) a d

theorem normalized_interval (hm : 0 < M) : BoundedRoots M X ↔
    ∀ z : ℂ, meromorphicOrderAt (normalized M X) z ≠ 0 →
      ∃ w : ℝ, |w| ≤ 1 ∧ z = ↑w := by
  have m := ofReal_ne_zero.mpr hm.ne'
  constructor
  · intro h z hz
    rw [normalized_change X hm] at hz
    obtain ⟨w,q,e⟩ := h _ hz
    rw [ofReal_mul] at e
    exact ⟨w,q,mul_left_cancel₀ m (mul_left_cancel₀ (neg_ne_zero.mpr I_ne_zero) e)⟩
  · intro h k hk
    have e : -I*((M:ℂ)*(I*k/M)) = k := by
      rw [mul_div_cancel₀ _ m]
      simp [← mul_assoc]
    obtain ⟨w,q,v⟩ := h (I*k/M) (by rw [normalized_change X hm,e]; exact hk)
    rw [v] at e
    exact ⟨w,q,by rw [ofReal_mul]; exact e.symm⟩

theorem normalized_order (D : Divisor X) (hm : 0 < M) (w : ℝ) :
    meromorphicOrderAt (normalized M X) (w:ℂ) = ↑(order M D w) := by
  rw [normalized_change X hm,← signed_order D,ofReal_mul]

theorem normalized_threshold (r : RationalLevel X) (hm : 0 < M) :
    meromorphicOrderAt (normalized M X) 0 = 0 := by
  let D := divisor r
  have o := opposite D r M 0
  rw [neg_zero] at o
  have e : order M D 0 = 0 := by omega
  simpa only [ofReal_zero,e,WithTop.coe_zero] using normalized_order D hm 0

theorem normalized_product (r : RationalLevel X) (D : Divisor X)
    (hm : 0 < M) (h : BoundedRoots M X) :
    ∃ C : ℂ, (C = 1 ∨ C = -1) ∧ ∀ z : ℂ, normalized M X z =
      C * ∏ w ∈ widths M D, ((z-w)/(z+w)) ^ order M D w := by
  obtain ⟨C,s,e⟩ := signed_product r D
  refine ⟨C,s,fun z => ?_⟩
  rw [normalized,e,widths,Finset.prod_image (width_injective D hm h)]
  congr 1
  refine Finset.prod_congr rfl fun b hb => ?_
  have p : I*(-I*((M:ℂ)*z)) = (M:ℂ)*z := by simp [← mul_assoc]
  have q : (↑(M*(b.re/M)):ℂ) = b := recover D hm h hb
  rw [order,q,p]
  rw [ofReal_mul] at q
  have ratio (w : ℂ) : ((M:ℂ)*z - M*w)/(M*z + M*w) = (z-w)/(z+w) := by
    rw [← mul_sub,← mul_add,mul_div_mul_left _ _ (ofReal_ne_zero.mpr hm.ne')]
  have u := ratio ↑(b.re/M)
  rw [q] at u
  rw [u]

end Toda.Well
