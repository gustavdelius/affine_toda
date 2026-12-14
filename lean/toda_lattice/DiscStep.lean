import DiscHalf
import AnalyticStep
open Filter Topology MeasureTheory Toda.NN Toda.Cylinder Toda.Transfer
open scoped BoundedContinuousFunction
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]

def halfPotential (m : Mesh P L) (g : GasData J R 0) : Field (Site 0 m.W × R) →ᵇ ℂ :=
  BoundedContinuousFunction.mkOfBound ⟨fun x => potential m g x / 2,
    (potential_cont m g).div_const _⟩ (rowMass m g) (by
    intro x y
    change dist (potential m g x / 2) (potential m g y / 2) ≤ _
    rw [dist_eq_norm,← sub_div,norm_div,Complex.norm_ofNat]
    have h := (norm_sub_le _ _).trans (add_le_add (potential_bound m g x) (potential_bound m g y))
    linarith)

def freeScale (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :=
  (1 / freeTrace m R) ^ ((↑(m.T+1:ℕ):ℝ)⁻¹)

def discStep (m : Mesh P L) (g : GasData J R 0) :=
  family (rowLaw m.W R) (freeScale m R) (halfPotential m g)

theorem scale_exp (m : Mesh P L) (g : GasData J R 0) :
    rowScale m g = freeScale m R * Real.exp (rowMass m g) := by
  rw [rowScale,scaleFactor,mass_time,div_eq_mul_one_div,
    Real.mul_rpow (Real.exp_pos _).le (by have := (freeTrace_spec m R).1; positivity),
    ← Real.exp_mul,mul_right_comm,mul_inv_cancel₀ (by positivity : (↑(m.T+1:ℕ):ℝ) ≠ 0),
    one_mul,mul_comm]
  rfl

theorem disc_step (m : Mesh P L) (g : GasData J R 0) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    discStep m g z = (rowScale m g : ℂ) • transferStep m.W R (discHalf m g hz) := by
  rw [discStep,family,scale_exp,Complex.ofReal_mul,mul_smul]
  apply congrArg (fun D : Slice (rowLaw m.W R) →L[ℂ] Slice (rowLaw m.W R) => (freeScale m R:ℂ) • D)
  apply sandwich_eq
  intro s t
  rw [exp_eval,exp_eval]
  change Complex.exp (z * (potential m g s / 2)) * Complex.exp (z * (potential m g t / 2)) = _
  simp only [discHalf,Complex.ofReal_exp,← Complex.exp_add]
  congr 1
  ring

theorem disc_physical (m : Mesh P L) (g : GasData J R 0) :
    discStep m g 1 = normalizedStep m g := by
  rw [disc_step m g (show ‖(1:ℂ)‖ ≤ 1 by simp),disc_one]
  rfl

theorem disc_domination (m : Mesh P L) (g : GasData J R 0) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖discStep m g z‖ ≤ ‖normalizedStep m (balancedGas g)‖ := by
  have he : rowScale m (balancedGas g) = rowScale m g := by
    unfold rowScale scaleFactor
    rw [split_sum]
  rw [disc_step _ _ hz,normalizedStep,he,norm_smul,norm_smul]
  exact mul_le_mul_of_nonneg_left (disc_bound m g hz) (norm_nonneg _)

end Toda.OS
