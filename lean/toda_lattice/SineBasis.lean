import SineModes

open Matrix Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

abbrev Index (W : ℕ) (R : Type) := Fin (W+1) × R

variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

def column (j : Index W R) : Row W R :=
  WithLp.toLp 2 fun p => if p.2 = j.2 then mode j.1 p.1 else 0

omit [Fintype R] in
theorem column_ne (j : Index W R) : column j ≠ 0 := by
  intro h
  apply mode_ne j.1
  funext i
  simpa [column] using congrArg (fun v : Row W R => v (i,j.2)) h

theorem column_orthogonal {i j : Index W R} (h : i ≠ j) : ⟪column i,column j⟫ = 0 := by
  rcases i with ⟨i,r⟩
  rcases j with ⟨j,s⟩
  by_cases hrs : r = s
  · subst s
    have hij : j ≠ i := fun he => h (by rw [he])
    simpa [EuclideanSpace.inner_eq_star_dotProduct,dotProduct,Fintype.sum_prod_type,column]
      using orthogonal hij
  · simp [EuclideanSpace.inner_eq_star_dotProduct,dotProduct,Fintype.sum_prod_type,column,
      hrs]

def unit (j : Index W R) := ‖column j‖⁻¹ • column j

theorem orthonormal : Orthonormal ℝ (unit (W := W) (R := R)) := by
  refine ⟨fun j => norm_smul_inv_norm (column_ne j), fun i j h => ?_⟩
  change ⟪unit i,unit j⟫ = 0
  rw [unit,unit,real_inner_smul_left,real_inner_smul_right,column_orthogonal h,mul_zero,mul_zero]

def basis (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    OrthonormalBasis (Index W R) ℝ (Row W R) :=
  OrthonormalBasis.mk orthonormal
    (orthonormal.linearIndependent.span_eq_top_of_card_eq_finrank' (by
      simp [Index,Row,Field,Site,Time])).ge

def precision (W : ℕ) (R : Type) [DecidableEq R] := covariance R (laplacian 0 W)

theorem column_eigen (j : Index W R) :
    precision W R *ᵥ (column j).ofLp = gap j.1 ^ 2 • (column j).ofLp := by
  funext ⟨u,r⟩
  by_cases h : r = j.2
  · subst r
    simpa [precision,covariance,mulVec,dotProduct,Fintype.sum_prod_type,column,Matrix.one_apply]
      using congrFun (eigen j.1) u
  · simp [precision,covariance,mulVec,dotProduct,Fintype.sum_prod_type,column,Matrix.one_apply,h]

theorem basis_eigen (j : Index W R) :
    toEuclideanCLM (𝕜 := ℝ) (precision W R) (basis W R j) = gap j.1 ^ 2 • basis W R j := by
  simp only [basis,OrthonormalBasis.coe_mk,unit,map_smul]
  rw [smul_comm (gap j.1 ^ 2)]
  congr 1
  exact WithLp.ofLp_injective 2 (by rw [ofLp_toEuclideanCLM]; exact column_eigen j)

theorem row_form (x : Row W R) :
    energy (precision W R) x = ∑ j, gap j.1 ^ 2 * ((basis W R).repr x j)^2 := by
  let b := basis W R
  let A := toEuclideanCLM (𝕜 := ℝ) (precision W R)
  have he : energy (precision W R) x = ⟪A x,x⟫ := by
    rw [EuclideanSpace.inner_eq_star_dotProduct,show (A x).ofLp = _ from
      ofLp_toEuclideanCLM (precision W R) x]
    simp [energy]
  rw [he]
  have ha : A x = ∑ j, A (b.repr x j • b j) := by rw [← map_sum,b.sum_repr]
  rw [ha]
  rw [sum_inner]
  refine Finset.sum_congr rfl fun j _ => ?_
  change ⟪A (b.repr x j • b j),x⟫ = gap j.1 ^ 2 * (b.repr x j)^2
  rw [map_smul,show A (b j) = gap j.1 ^ 2 • b j from basis_eigen j,
    real_inner_smul_left,real_inner_smul_left,b.repr_apply_apply]
  ring

theorem distance_form (x y : Row W R) :
    ‖x-y‖^2 = ∑ j, ((basis W R).repr x j - (basis W R).repr y j)^2 := by
  rw [← (basis W R).repr.norm_map (x-y),map_sub,PiLp.norm_sq_eq_of_L2]
  simp [Real.norm_eq_abs]

end Toda.Cylinder.Sine
