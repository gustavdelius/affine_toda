import GaussianLaw
import Cylinder
open MeasureTheory Matrix Toda.Density
open scoped ENNReal RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder
variable {R J : Type} [Fintype R] [DecidableEq R] [Fintype J] {T W : ℕ}

abbrev Row (W : ℕ) (R : Type) := Field (Site 0 W × R)

def joinRows (T W : ℕ) (R : Type) [Fintype R] :
    (Time T → Row W R) ≃L[ℝ] Field (Site T W × R) :=
  LinearEquiv.toContinuousLinearEquiv
    { toFun := fun x => WithLp.toLp 2 fun p => x p.1.1 ((0,p.1.2),p.2)
      invFun := fun x t => WithLp.toLp 2 fun p => x ((t,p.1.2),p.2)
      left_inv := by
        intro x; funext t; ext ⟨⟨i,u⟩,j⟩
        rw [show i = 0 from (show ∀ u : Time 0, u = 0 by decide) i]
      right_inv := by intro x; rfl
      map_add' := by intros; rfl
      map_smul' := by intros; rfl }

theorem component_energy {S : Type} [Fintype S] [DecidableEq S] (A : Matrix S S ℝ)
    (x : Field (S × R)) :
    energy (covariance R A) x =
      ∑ r, (fun u => x (u,r)) ⬝ᵥ A *ᵥ (fun u => x (u,r)) := by
  simp [energy,covariance,dotProduct,Matrix.mulVec,Fintype.sum_prod_type,Matrix.one_apply]
  rw [Finset.sum_comm]

def spaceSq (x : Fin (W+1) → ℝ) : ℝ :=
  (x 0)^2 + (∑ k : Fin W, (x k.succ - x k.castSucc)^2) + (x (Fin.last W))^2

theorem split_scalar (x : Site T W → ℝ) :
    x ⬝ᵥ laplacian T W *ᵥ x =
      (∑ t, spaceSq (fun i => x (t,i))) +
        ∑ t, ∑ i, (x (t+1,i) - x (t,i))^2 := by
  rw [kinetic_form,Fintype.sum_sum_type,Fintype.sum_sum_type,
    Fintype.sum_prod_type,Fintype.sum_prod_type,add_comm]
  simp only [spaceSq,Finset.sum_add_distrib,temporal,right_wall]
  simp_rw [Fin.sum_univ_succ (f := fun i : Fin (W+1) => _)]
  simp only [left_wall,spatial,Finset.sum_add_distrib]

omit [DecidableEq R] in
theorem time_single (f : Time 0 → ℝ) : ∑ t, f t = f 0 := Fin.sum_univ_one f

theorem row_energy (x : Row W R) :
    energy (covariance R (laplacian 0 W)) x =
      ∑ r, spaceSq (fun i => x ((0,i),r)) := by
  rw [component_energy]
  simp [split_scalar,time_single,show (1 : Time 0) = 0 by decide]

def timeSq (x : Time T → Row W R) : ℝ := ∑ t, ‖x t - x (t+1)‖^2

omit [DecidableEq R] in
theorem row_norm (x y : Row W R) :
    ‖x-y‖^2 = ∑ r, ∑ i, (y ((0,i),r) - x ((0,i),r))^2 := by
  rw [norm_sub_rev,PiLp.norm_sq_eq_of_L2]
  simp [Fintype.sum_prod_type,Real.norm_eq_abs,time_single]
  rw [Finset.sum_comm]

theorem split_energy (x : Time T → Row W R) :
    energy (covariance R (laplacian T W)) (joinRows T W R x) =
      (∑ t, energy (covariance R (laplacian 0 W)) (x t)) + timeSq x := by
  rw [component_energy]
  simp only [split_scalar,Finset.sum_add_distrib,row_energy,timeSq,row_norm]
  congr 1
  · rw [Finset.sum_comm]; rfl
  · rw [Finset.sum_comm]; rfl

end Toda.Cylinder
