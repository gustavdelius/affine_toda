import StableSteps
import FreeOrder
open Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open Toda.Transfer Real
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]

def freeShare (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :=
  (spectralRadius ℂ (freeRow m R)).toReal^(m.T+1) / freeTrace m R

def scaledRadius (m : Mesh P L) (g : GasData J R 0) :=
  rowScale m g * (spectralRadius ℂ (rowStep m g)).toReal

theorem radius_bounds (m : Mesh P L) (g : GasData J R 0) :
    freeShare m R ≤ scaledRadius m g ^ (m.T+1) ∧
    scaledRadius m g ^ (m.T+1) ≤ latticeXi m (balancedGas g) Fin.elim0 := by
  rw [scaledRadius,mul_pow,rowScale,rpow_inv_natCast_pow (scale_pos m g).le (Nat.succ_ne_zero _)]
  constructor
  · have h := pow_le_pow_left₀ (mul_nonneg (Real.exp_pos _).le ENNReal.toReal_nonneg)
      (comparison_free m g) (m.T+1)
    refine le_trans ?_ (mul_le_mul_of_nonneg_left h (scale_pos m g).le)
    rw [mul_pow,← Real.exp_nat_mul,mul_neg,scaleFactor,mass_time,Real.exp_neg,freeShare]
    have hp := (Real.exp_pos ((↑(m.T+1:ℕ):ℝ)*rowMass m g)).ne'
    exact le_of_eq (by field_simp)
  · refine le_trans ?_ (norm_gas m g)
    apply mul_le_mul_of_nonneg_left _ (scale_pos m g).le
    apply pow_le_pow_left₀ ENNReal.toReal_nonneg
    simpa using ENNReal.toReal_mono ENNReal.coe_ne_top (spectralRadius_le_nnNorm (𝕜 := ℂ) (rowStep m g))

end Toda.OS
