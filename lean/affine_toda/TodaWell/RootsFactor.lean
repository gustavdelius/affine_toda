module

public import TodaWell.Roots

/-! Reflection pairs the complete rational function, including its constant phase. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Complex Filter Topology Toda.Channel

variable {X : ℂ → ℂ}

def paired (D : Divisor X) (k : ℂ) : ℂ :=
  ∏ b ∈ D.roots, ((I*k-b)/(I*k+b)) ^ D.ord b

theorem paired_negative (D : Divisor X) (k : ℂ) :
    paired D (-k) = (paired D k)⁻¹ := by
  rw [paired,paired,← Finset.prod_inv_distrib]
  refine Finset.prod_congr rfl fun b _ => ?_
  rw [← inv_zpow,inv_div,
    show I*(-k)-b = -(I*k+b) by ring,show I*(-k)+b = -(I*k-b) by ring,neg_div_neg_eq]

theorem paired_constant (h : RationalLevel X) (D : Divisor X) :
    ∃ C : ℂ, ∀ k, X k = C * paired D k := by
  obtain ⟨S,n,f⟩ := h.factors
  obtain ⟨C,_,p⟩ := f.2
  have eq : D.roots = lowerRoots S := by
    ext b
    rw [D.support,mem_lowerRoots,f.1,factor_order f,← WithTop.coe_zero,Ne,Ne,WithTop.coe_inj]
  obtain ⟨l,u⟩ := lower_parts f h
  refine ⟨C,fun k => ?_⟩
  rw [paired,eq,congrFun p k]
  congr 1
  rw [← Finset.prod_filter_mul_prod_filter_not S (fun z => z.im < 0),l,u,
    Finset.prod_image (mul_right_injective₀ (neg_ne_zero.mpr I_ne_zero)).injOn,
    Finset.prod_image (mul_right_injective₀ I_ne_zero).injOn,← Finset.prod_mul_distrib]
  refine Finset.prod_congr rfl fun b _ => ?_
  have i : n (-I*b) = D.ord b :=
    WithTop.coe_inj.mp ((factor_order f _).symm.trans (D.order b))
  have j : n (I*b) = -n (-I*b) := by rw [neg_mul,order_reflect f h.reciprocal,neg_neg]
  have e : (k - -I*b)/(k-I*b) = (I*k-b)/(I*k+b) := by
    rw [← mul_div_mul_left _ _ I_ne_zero]
    simp [sub_eq_add_neg,mul_add,← mul_assoc]
  rw [j,i,zpow_neg,← div_eq_mul_inv,← div_zpow,e]

theorem signed_product (h : RationalLevel X) (D : Divisor X) :
    ∃ C : ℂ, (C = 1 ∨ C = -1) ∧ ∀ k, X k =
      C * ∏ b ∈ D.roots, ((I*k-b)/(I*k+b)) ^ D.ord b := by
  obtain ⟨C,e⟩ := paired_constant h D
  refine ⟨C,sq_eq_one_iff.mp ?_,e⟩
  obtain ⟨k,hk⟩ := (h.reciprocal 0).exists
  rw [e k,e (-k),paired_negative] at hk
  have p : paired D k ≠ 0 := by
    intro v
    simp [v] at hk
  rw [mul_mul_mul_comm,mul_inv_cancel₀ p,mul_one,← sq] at hk
  exact hk

end Toda.Well
