import CycleMode
import SineResolution
open Finset Matrix Toda.Newton Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {T W : ℕ}

def spatialColumn (j : Fin (W+1)) (u : Time T) (x : Site T W) :=
  timeKernel (decay j) (x.1-u) * mode j (0,x.2)

theorem spatial_equation (j : Fin (W+1)) (u : Time T) (x : Site T W) :
    (laplacian T W *ᵥ spatialColumn j u) x =
      (if x.1 = u then 1 else 0) * mode j (0,x.2) := by
  obtain ⟨t,i⟩ := x
  let g := timeKernel (decay j) (T := T)
  have hl : leftValue (spatialColumn j u) t i = g (t-u) * leftValue (mode j) 0 i := by
    cases i using Fin.cases <;> simp [spatialColumn,g,leftValue]
  have hr : rightValue (spatialColumn j u) t i = g (t-u) * rightValue (mode j) 0 i := by
    cases i using Fin.lastCases <;> simp [spatialColumn,g,rightValue]
  have he := congrFun (eigen j) (0,i)
  rw [laplacian_at,Pi.smul_apply,smul_eq_mul,Subsingleton.elim ((0:Fin 1)+1) 0,
    Subsingleton.elim ((0:Fin 1)-1) 0] at he
  have hc := cycle_equation (decay_pos j) (decay_lt j) (t-u)
  simp only [← roots,sub_eq_zero] at hc
  rw [laplacian_at,hl,hr]
  simp only [spatialColumn,g,show t+1-u=t-u+1 by abel,show t-1-u=t-u-1 by abel]
  rw [← hc]
  linear_combination timeKernel (decay j) (t-u) * he

theorem spatial_green (x y : Site T W) :
    green T W x y = 2 / width W * ∑ j,
      mode j (0,y.2) * (timeKernel (decay j) (x.1-y.1) * mode j (0,x.2)) := by
  have hw : 0 < width W := by unfold width; positivity
  have he : (fun z => green T W z y) =
      (2 / width W) • ∑ j, mode j (0,y.2) • spatialColumn j y.1 := by
    apply Matrix.mulVec_injective_iff_isUnit.mpr (network T W).pd.isUnit
    funext z
    unfold green
    rw [green_column (network T W),mulVec_smul,Pi.smul_apply,smul_eq_mul,Matrix.mulVec_sum,
      Finset.sum_apply]
    simp_rw [mulVec_smul,Pi.smul_apply,smul_eq_mul,spatial_equation,
      mul_left_comm (mode _ (0,y.2)) (if z.1 = y.1 then (1:ℝ) else 0)]
    rw [← mul_sum,resolution]
    rcases z with ⟨t,i⟩
    rcases y with ⟨u,l⟩
    simp only [Prod.mk.injEq]
    split_ifs <;> simp_all
    field_simp
  have h := congrFun he x
  simpa only [Pi.smul_apply,smul_eq_mul,Finset.sum_apply,spatialColumn] using h

end Toda.Cylinder.Sine
