module

public import Mathlib.Analysis.InnerProductSpace.GramSchmidtOrtho

/-! Complex Hadamard estimate from orthonormalizing the columns. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix InnerProductSpace

theorem hadamard {k : ℕ} (A : Matrix (Fin k) (Fin k) ℂ)
    {d : ℝ} (hd : 0 ≤ d) (h : ∀ i j, ‖A i j‖ ≤ d) :
    ‖A.det‖ ≤ (Real.sqrt k)^k * d^k := by
  let v : Fin k → EuclideanSpace ℂ (Fin k) := fun j => WithLp.toLp 2 (fun i => A i j)
  let a := EuclideanSpace.basisFun (Fin k) ℂ
  have dim : Module.finrank ℂ (EuclideanSpace ℂ (Fin k)) = Fintype.card (Fin k) := by simp
  let b := gramSchmidtOrthonormalBasis dim v
  have eq : a.toBasis.toMatrix v = A := by
    ext i j
    rw [Module.Basis.toMatrix_apply, OrthonormalBasis.coe_toBasis_repr_apply]
    rfl
  have split : ‖A.det‖ = ‖b.toBasis.det v‖ := by
    have u := a.det_to_matrix_orthonormalBasis b
    rw [Module.Basis.det_apply] at u
    rw [← eq, ← Module.Basis.toMatrix_mul_toMatrix a.toBasis b.toBasis v,
      Matrix.det_mul, norm_mul]
    change ‖(a.toBasis.toMatrix b).det‖ * _ = _
    rw [u, one_mul, Module.Basis.det_apply]
  have col (j) : ‖v j‖ ≤ Real.sqrt k * d := by
    rw [EuclideanSpace.norm_eq]
    have le : ∑ i, ‖A i j‖^2 ≤ ∑ _i : Fin k, d^2 := by
      exact Finset.sum_le_sum fun i _ => pow_le_pow_left₀ (norm_nonneg _) (h i j) 2
    rw [Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul] at le
    exact (Real.sqrt_le_sqrt le).trans_eq (by rw [Real.sqrt_mul (by positivity), Real.sqrt_sq hd])
  rw [split, show b.toBasis.det v = _ from gramSchmidtOrthonormalBasis_det dim v,
    norm_prod, ← mul_pow]
  rw [show (Real.sqrt k * d)^k = ∏ _i : Fin k, (Real.sqrt k * d) by simp]
  refine Finset.prod_le_prod₀ (fun _ _ => norm_nonneg _) fun i _ => ?_
  refine (norm_inner_le_norm _ _).trans ?_
  change ‖b i‖ * ‖v i‖ ≤ _
  rw [b.norm_eq_one,one_mul]
  exact col i

end Toda.Pais
