module

public import TodaContinuum.MinorTuple
public import TodaResolvent.PaisMajorant
public import Mathlib.Algebra.BigOperators.Ring.Finset

/-! Weighted meshes need a bound on their total mass. The number of sites
times the maximum weight can grow without bound. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Matrix Finset
variable {n : ℕ} (K : Matrix (Fin n) (Fin n) ℂ) (w : Fin n → ℝ)

theorem mass (k : ℕ) :
    (∑ f : Fin k → Fin n, ∏ i, w (f i)) = (∑ i, w i)^k := by
  exact (Fintype.sum_pow w k).symm

theorem bound {M D : ℝ} (_hm : 0 ≤ M) (hd : 0 ≤ D) (hw : ∀ i, 0 ≤ w i)
    (sum : ∑ i, w i ≤ M) (b : ∀ i j, ‖K i j‖ ≤ D) (k : ℕ) :
    ‖Pais.minors (weighted K w) k‖ ≤ (Real.sqrt k)^k * (D*M)^k / k.factorial := by
  rw [weighted_sum,norm_div,Complex.norm_natCast]
  apply div_le_div_of_nonneg_right _ (by positivity)
  calc
    _ ≤ ∑ f : Fin k → Fin n, (∏ i, w (f i)) * ((Real.sqrt k)^k * D^k) := by
        refine norm_sum_le_of_le _ fun f _ => ?_
        simp only [norm_mul,norm_prod,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg (hw _)]
        exact mul_le_mul_of_nonneg_left
          (Pais.hadamard _ hd (fun i j => b (f i) (f j)))
          (Finset.prod_nonneg fun _ _ => hw _)
    _ = (∑ i, w i)^k * ((Real.sqrt k)^k * D^k) := by rw [← sum_mul,mass]
    _ ≤ M^k * ((Real.sqrt k)^k * D^k) := by
        have h0 : 0 ≤ ∑ i, w i := Finset.sum_nonneg fun i _ => hw i
        exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ h0 sum k) (by positivity)
    _ = _ := by rw [mul_pow]; ring

end Toda.Minor
