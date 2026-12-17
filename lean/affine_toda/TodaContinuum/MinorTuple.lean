module

public import TodaResolvent.PaisFredholm
public import Mathlib.Data.Fintype.Perm

/-! Principal minors as an unrestricted tuple sum. Repeated coordinates give
zero, and each set of k distinct sites occurs in k! different orders. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Matrix Finset
variable {n : ℕ} (K : Matrix (Fin n) (Fin n) ℂ)

theorem fiber {k : ℕ} (s : Finset (Fin n)) (hs : s.card = k) :
    (∑ f : Fin k → Fin n, if univ.image f = s then (K.submatrix f f).det else 0) =
    (k.factorial : ℂ) * (K.submatrix (Subtype.val : s → Fin n) Subtype.val).det := by
  rw [← Finset.sum_filter]
  let a := (K.submatrix (Subtype.val : s → Fin n) Subtype.val).det
  have total : (∑ _ : Fin k ≃ s, a) = (k.factorial : ℂ) * a := by
    rw [Finset.sum_const,Finset.card_univ,Fintype.card_equiv (Finset.equivFinOfCardEq hs).symm,
      Fintype.card_fin,nsmul_eq_mul]
  rw [← total]
  symm
  refine Finset.sum_bij (fun e _ i => (e i).val) ?_ ?_ ?_ ?_
  · intro e _
    refine mem_filter.mpr ⟨mem_univ _,?_⟩
    ext j
    constructor
    · intro h
      obtain ⟨i,_,rfl⟩ := mem_image.mp h
      exact (e i).property
    · intro h
      obtain ⟨i,hi⟩ := e.surjective ⟨j,h⟩
      exact mem_image.mpr ⟨i,mem_univ _,congrArg Subtype.val hi⟩
  · intro e _ d _ h
    exact Equiv.ext fun i => Subtype.ext (congrFun h i)
  · intro f hf
    have eq := (mem_filter.mp hf).2
    let g : Fin k → s := fun i => ⟨f i,by rw [← eq]; exact mem_image_of_mem f (mem_univ i)⟩
    have b : Function.Bijective g := by
      apply (Fintype.bijective_iff_surjective_and_card g).mpr
      refine ⟨?_,by rw [Fintype.card_fin,Fintype.card_coe,hs]⟩
      intro j
      obtain ⟨i,_,hi⟩ := mem_image.mp (show j.val ∈ univ.image f by rw [eq]; exact j.property)
      exact ⟨i,Subtype.ext hi⟩
    exact ⟨Equiv.ofBijective g b,mem_univ _,rfl⟩
  · intro e _
    exact (Matrix.det_submatrix_equiv_self e (K.submatrix Subtype.val Subtype.val)).symm

theorem tuples (k : ℕ) :
    Pais.minors K k = (∑ f : Fin k → Fin n, (K.submatrix f f).det) / k.factorial := by
  have nf : (k.factorial : ℂ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero k
  rw [eq_div_iff nf, mul_comm, Pais.minors, Finset.mul_sum]
  calc
    _ = ∑ s ∈ univ.powersetCard k, ∑ f : Fin k → Fin n,
          if univ.image f = s then (K.submatrix f f).det else 0 :=
      Finset.sum_congr rfl fun s hs => (fiber K s (mem_powersetCard.mp hs).2).symm
    _ = _ := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun f _ => ?_
      rw [Finset.sum_ite_eq]
      by_cases h : Function.Injective f
      · exact ite_eq_left (mem_powersetCard.mpr ⟨subset_univ _,
          by rw [card_image_of_injective _ h,card_univ,Fintype.card_fin]⟩)
      · obtain ⟨i,j,e,ne⟩ := Function.not_injective_iff.mp h
        have d : (K.submatrix f f).det = 0 :=
          Matrix.det_zero_of_column_eq ne (fun l => by simp only [submatrix_apply,e])
        simp [d]

def weighted (w : Fin n → ℝ) : Matrix (Fin n) (Fin n) ℂ :=
  Matrix.of fun i j => K i j * (w j : ℂ)

theorem weighted_sum (w : Fin n → ℝ) (k : ℕ) :
    Pais.minors (weighted K w) k =
      (∑ f : Fin k → Fin n, (∏ i, (w (f i) : ℂ)) * (K.submatrix f f).det) / k.factorial := by
  rw [tuples]
  apply congrArg (· / (k.factorial : ℂ))
  refine Finset.sum_congr rfl fun f _ => ?_
  rw [← Matrix.det_mul_row]
  congr 1
  ext i j
  exact mul_comm _ _

end Toda.Minor
