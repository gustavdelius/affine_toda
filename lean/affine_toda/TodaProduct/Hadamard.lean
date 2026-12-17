module

public import TodaProduct.Growth
public import TodaResolvent.PaisHadamard

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

/-- Hadamard's inequality with a separate bound for each column. -/
theorem column_bound {k : ℕ} (A : Matrix (Fin k) (Fin k) ℂ)
    (d : Fin k → ℝ) (h : ∀ j, Real.sqrt (∑ i, ‖A i j‖^2) ≤ d j) :
    ‖A.det‖ ≤ ∏ i, d i := by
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
  rw [split,show b.toBasis.det v = _ from gramSchmidtOrthonormalBasis_det dim v,norm_prod]
  refine Finset.prod_le_prod₀ (fun _ _ => norm_nonneg _) fun i _ => ?_
  refine (norm_inner_le_norm _ _).trans ?_
  change ‖b i‖ * ‖v i‖ ≤ _
  rw [b.norm_eq_one,one_mul,EuclideanSpace.norm_eq]
  exact h i

omit [CompleteSpace E] [SecondCountableTopology E] in
theorem orthogonal_bound {κ : Type} [Fintype κ] [DecidableEq κ]
    {e : κ → E} (p : Orthonormal ℂ e) (u : κ → E) :
    ‖(1 + Matrix.of (fun i j : κ => inner ℂ (e i) (u j))).det‖ ≤
      ∏ j, (1 + ‖u j‖) := by
  let a := (Fintype.equivFin κ).symm
  rw [← Matrix.det_submatrix_equiv_self a, ← Equiv.prod_comp a (fun j => 1 + ‖u j‖)]
  apply column_bound
  intro j
  let x := e (a j) + u (a j)
  have b := (p.comp a a.injective).sum_inner_products_le (s := Finset.univ) x
  have e' (i) : (1 + Matrix.of (fun i j : κ => inner ℂ (e i) (u j)) : Matrix κ κ ℂ)
      (a i) (a j) = inner ℂ (e (a i)) x := by
    simp only [Matrix.add_apply,Matrix.one_apply,Matrix.of_apply,x,inner_add_right,
      orthonormal_iff_ite.mp p]
  simp only [Matrix.submatrix_apply,e']
  exact (Real.sqrt_le_sqrt b).trans ((Real.sqrt_sq (norm_nonneg x)).le.trans
    ((norm_add_le _ _).trans (by rw [p.norm_eq_one])))

end Toda.ProdDet
