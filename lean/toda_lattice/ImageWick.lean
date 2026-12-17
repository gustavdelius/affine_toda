import DeltaLimit
import ShiftCov
open Filter Topology Real Toda.NN Toda.Transfer Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {T W l : ℕ} {R : Type} [Fintype R] {L : ℝ}

theorem wick_row (x : Site T W) (q : Field R) :
    wickFactor (green T W) (0,x.2) q = wickFactor (green T W) x q := by
  simp only [wickFactor,spatial_green,sub_self]

def imageLog (x : Fin l → Site T W) (q : Fin l → Field R) :=
  (∑ i, ∑ j, deltaCov (x i) (x j) * ⟪q i,q j⟫) / 2

variable [DecidableEq R]

def openEnergy (x : Fin l → Site T W) (q : Fin l → Field R) :=
  ∑ i, ∑ j, ⟪pointShift (x i).2 (q i),
    propagate (Nat.dist (x i).1.val (x j).1.val) (pointShift (x j).2 (q j))⟫

/-- The diagonal of the difference survives the periodic Wick subtraction.
Repeated sites are permitted. -/
theorem wick_open (x : Fin l → Site T W) (q : Fin l → Field R) :
    (∏ i, wickFactor (green T W) (0,(x i).2) (q i)) * exp (-openEnergy x q / 2) =
      wickInteraction (green T W) x q * exp (imageLog x q) := by
  simp_rw [fun i => wick_row (x i) (q i)]
  rw [← wick_cancel,boltzmann,energy_pairs,mul_assoc,← exp_add]
  congr 2
  simp only [openEnergy,point_pair,imageLog,deltaCov,sub_mul,Finset.sum_sub_distrib]
  ring

omit [DecidableEq R] in
theorem imageLog_bound (hL : 0 < L) (m : Mesh 1 L) (x : Fin l → Site m.T m.W)
    (q : Fin l → Field R)
    (ht : ∀ i j, (Nat.dist (x i).1.val (x j).1.val:ℝ) * m.a ≤ 1/2) :
    ‖imageLog x q‖ ≤ (∑ i, ∑ j, (∑' n, capImage L n) * ‖⟪q i,q j⟫‖) / 2 := by
  rw [imageLog,norm_div,Real.norm_of_nonneg (by norm_num : (0:ℝ) ≤ 2)]
  apply div_le_div_of_nonneg_right _ (by norm_num)
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => ?_)
  rw [norm_mul]
  exact mul_le_mul_of_nonneg_right (delta_bound hL m _ _ (ht i j)) (norm_nonneg _)

namespace Schedule
variable (b : Schedule L)

omit [DecidableEq R] in
theorem imageLog_limit (x : ∀ i, Fin l → Site (b.t i) (b.w i)) (q : Fin l → Field R)
    (s : Fin l → Fin l → ℝ) (X : Fin l → ℝ)
    (hs : ∀ j k, Tendsto (fun i => (Nat.dist (x i j).1.val (x i k).1.val:ℝ) * dt (b.t i))
      atTop (𝓝 (s j k)))
    (hx : ∀ j, Tendsto (fun i => coord (x i j).2 * dt (b.t i)) atTop (𝓝 (X j)))
    (ht : ∀ j k, ∀ᶠ i in atTop, (Nat.dist (x i j).1.val (x i k).1.val:ℝ) * dt (b.t i) ≤ 1/2) :
    Tendsto (fun i => imageLog (x i) q) atTop
      (𝓝 ((∑ j, ∑ k, (∑' n, continuumImage L (s j k) (X j) (X k) n) * ⟪q j,q k⟫) / 2)) := by
  unfold imageLog
  apply Tendsto.div_const
  apply tendsto_finsetSum
  intro j _
  apply tendsto_finsetSum
  intro k _
  exact (b.delta_limit (fun i => x i j) (fun i => x i k)
    (hs j k) (hx j) (hx k) (ht j k)).mul_const _

end Schedule
end Toda.Cylinder.Sine
