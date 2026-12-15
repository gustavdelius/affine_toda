import SlabWeights
import ImageIdentity
open Real Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

def pointShift (x : Fin (W+1)) (q : Field R) :=
  shift (insertAt ((0:Time 0),x) q)

theorem charge_repr (x : Fin (W+1)) (q : Field R) (j : Index W R) :
    B W R (insertAt (0,x) q) j = ‖column j‖⁻¹ * (mode j.1 (0,x) * q j.2) := by
  rw [B,OrthonormalBasis.repr_apply_apply,basis,OrthonormalBasis.coe_mk,unit,real_inner_smul_left]
  simp [EuclideanSpace.inner_eq_star_dotProduct,dotProduct,Fintype.sum_prod_type,
    insertAt,column,Time,ite_mul,mul_ite,Finset.sum_ite_irrel,mul_comm]

theorem point_value (x : Fin (W+1)) (q : Field R) (j : Index W R) :
    pointShift x q j = mode j.1 (0,x) * q j.2 / √(width W * sinh (rate j.1)) := by
  change (√(stiff j))⁻¹ * B W R (insertAt (0,x) q) j = _
  rw [charge_repr,← mul_assoc,← mul_inv,← sqrt_sq (norm_nonneg (column j)),column_norm,
    ← sqrt_mul (stiff_pos j).le,stiff,r,stiff_eq]
  rw [show 2 * sinh (rate j.1) * (width W / 2) = width W * sinh (rate j.1) by ring,
    div_eq_mul_inv,mul_comm]

theorem point_pair (x y : Fin (W+1)) (q p : Field R) (h : ℕ) :
    ⟪pointShift x q,propagate h (pointShift y p)⟫ = openCov h x y * ⟪q,p⟫ := by
  rw [EuclideanSpace.inner_eq_star_dotProduct,dotProduct,Fintype.sum_prod_type,
    openCov,Finset.mul_sum,Finset.sum_mul]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [EuclideanSpace.inner_eq_star_dotProduct,dotProduct,Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  change decay j ^ h * pointShift y p (j,i) * pointShift x q (j,i) = _ * (p i * q i)
  have hw : 0 < width W := by unfold width; positivity
  have hs : 0 < sinh (rate j) := sinh_pos_iff.mpr (eta_pos (gap_pos j))
  rw [point_value,point_value,stiff_eq]
  dsimp only
  rw [← mul_div_assoc (decay j ^ h),div_mul_div_comm,← sq,sq_sqrt (mul_pos hw hs).le]
  ring

end Toda.Cylinder.Sine
