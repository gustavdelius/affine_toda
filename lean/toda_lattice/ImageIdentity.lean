import Mathlib.Data.Nat.Dist
import CycleImages
import SpatialGreen
open Filter Topology Real Toda.NN Toda.Newton Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {T W : ℕ} {L : ℝ}

def openCov (h : ℕ) (x y : Fin (W+1)) :=
  2 / width W * ∑ j, mode j (0,y) *
    (decay j ^ h / ((decay j)⁻¹-decay j) * mode j (0,x))

theorem openCov_symm (h : ℕ) (x y : Fin (W+1)) :
    openCov h x y = openCov h y x := by
  unfold openCov
  apply congrArg (fun a : ℝ => 2 / width W * a)
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem time_diff (t u : Time T) (hu : u ≤ t) :
    (t-u).val = t.val-u.val := by
  have h := Fin.intCast_val_sub_eq_sub_add_ite t u
  rw [ite_eq_left hu] at h
  omega

theorem correction (m : Mesh 1 L) (x y : Site m.T m.W) (ht : y.1 ≤ x.1) :
    let h := x.1.val - y.1.val
    green m.T m.W x y - openCov h x.2 y.2 =
      ∑' j, latticeImage m (h*m.a) (coord x.2*m.a) (coord y.2*m.a) j := by
  intro h
  have hh : h ≤ m.T+1 := (Nat.sub_le _ _).trans x.1.isLt.le
  rw [tsum_eq_sum (s := Finset.range (m.W+1)) (fun j hj => by
    rw [latticeImage,dite_eq_right (mt Finset.mem_range.mpr hj)]),← Fin.sum_univ_eq_sum_range,
    spatial_green,openCov,← mul_sub,← Finset.sum_sub_distrib,Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [one_image m _ _ h hh j,timeKernel,time_diff _ _ ht]
  dsimp only [h]
  ring

def deltaCov (x y : Site T W) :=
  green T W x y - openCov (Nat.dist x.1.val y.1.val) x.2 y.2

theorem delta_symm (x y : Site T W) : deltaCov x y = deltaCov y x := by
  rw [deltaCov,deltaCov,Nat.dist_comm,openCov_symm,green,green_symm (network T W)]

theorem delta_image (m : Mesh 1 L) (x y : Site m.T m.W) :
    deltaCov x y =
      ∑' j, latticeImage m (Nat.dist x.1.val y.1.val * m.a)
        (coord x.2*m.a) (coord y.2*m.a) j := by
  rcases le_total y.1 x.1 with h|h
  · rw [deltaCov,Nat.dist_eq_sub_of_le_right (Fin.le_def.mp h)]
    exact correction m x y h
  · rw [delta_symm,deltaCov,Nat.dist_comm x.1.val,Nat.dist_eq_sub_of_le_right (Fin.le_def.mp h),
      correction m y x h]
    refine tsum_congr fun j => ?_
    rw [latticeImage,latticeImage]
    split
    · rw [waveImage,waveImage,mul_comm (sin _) (sin _)]
    · rfl

theorem delta_bound (hL : 0 < L) (m : Mesh 1 L) (x y : Site m.T m.W)
    (ht : (Nat.dist x.1.val y.1.val:ℝ) * m.a ≤ 1/2) :
    ‖deltaCov x y‖ ≤ ∑' j, capImage L j := by
  rw [delta_image m x y]
  apply image_sum_bound hL m _ ht
  exact mul_nonneg (Nat.cast_nonneg _) m.pos.le

end Toda.Cylinder.Sine
