import Convergence

open Finset MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {P L : ℝ} [Fact (0 < P)] {M : ℕ}

/-- The diagonal has zero product measure. Use the already proved integral
at exponent 1/2, independently of the actual charges. -/
theorem ae_distinct (hL : 0 < L) (v : Fin M → Point P) (hv : Function.Injective v) (N : ℕ) :
    ∀ᵐ x ∂area P L N, Function.Injective (Sum.elim x v) := by
  obtain ⟨_,_,h⟩ := integral_bound P L hL (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num)
  obtain ⟨_,_,hh⟩ := h M v hv
  filter_upwards [(hh N).1] with x hx
  let r := min P L / 4
  let f := fun i => labelDist x v r i ^ (-(1/2:ℝ))
  have hf (i) : f i ≠ 0 := by
    have hn := ne_top_of_le_ne_top ENNReal.ofReal_ne_top (sep_le (r := r) x v i)
    simp [f, ENNReal.rpow_eq_zero_iff, hn]
  have he : (∏ i, f i) < ⊤ := by
    rw [Fintype.prod_sum_type]
    exact hx
  intro i j hij
  by_contra hne
  have hd := sep_pair (r := r) x v i j hne
  rw [hij] at hd
  have hzero : labelDist x v r i = 0 := by
    simpa [distance] using hd
  have ht : f i = ⊤ := by
    rw [show f i = labelDist x v r i ^ (-(1/2:ℝ)) from rfl, hzero,
      ENNReal.zero_rpow_of_neg (by norm_num : -(1/2:ℝ) < 0)]
  apply he.ne
  rw [← Finset.mul_prod_erase _ f (mem_univ i), ht,
    ENNReal.top_mul (Finset.prod_ne_zero_iff.mpr (fun j _ => hf j))]

end Toda.NN
