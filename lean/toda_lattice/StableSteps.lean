import NormGas
open Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open Toda.Transfer Real
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]

/-- This normalization uses one fixed reference circumference, even for
powers corresponding to different durations. -/
def rowScale (m : Mesh P L) (g : GasData J R 0) :=
  (scaleFactor m g) ^ ((↑(m.T+1:ℕ):ℝ)⁻¹)

def normalizedStep (m : Mesh P L) (g : GasData J R 0) :=
  (rowScale m g : ℂ) • rowStep m g

theorem rowScale_pos (m : Mesh P L) (g : GasData J R 0) : 0 < rowScale m g :=
  rpow_pos_of_pos (scale_pos m g) _

theorem normalized_norm (m : Mesh P L) (g : GasData J R 0) :
    ‖normalizedStep m g‖^(m.T+1) ≤ latticeXi m (balancedGas g) Fin.elim0 := by
  rw [normalizedStep,norm_smul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos (rowScale_pos m g),
    mul_pow,rowScale,rpow_inv_natCast_pow (scale_pos m g).le (Nat.succ_ne_zero _)]
  exact norm_gas m g

theorem time_bound (m : Mesh P L) (g : GasData J R 0) {C : ℝ}
    (hc : latticeXi m (balancedGas g) Fin.elim0 ≤ Real.exp (C*P)) (n : ℕ) :
    ‖normalizedStep m g ^ n‖ ≤ Real.exp (C*(n*m.a)) := by
  have h (k : ℕ) : Real.exp (C*(k*m.a)) = Real.exp (C*m.a)^k := by
    rw [← Real.exp_nat_mul]; congr 1; ring
  rw [h]
  by_cases hn : n = 0
  · rw [hn,pow_zero,pow_zero]
    exact ContinuousLinearMap.norm_id_le
  apply (norm_pow_le' _ (Nat.pos_of_ne_zero hn)).trans
  apply pow_le_pow_left₀ (norm_nonneg _)
  apply le_of_pow_le_pow_left₀ (Nat.succ_ne_zero m.T) (Real.exp_pos _).le
  rw [← h,Nat.cast_succ,m.time]
  exact (normalized_norm m g).trans hc

theorem stable_steps {a : ℕ → ℝ} {T W : ℕ → ℕ}
    (ha : ∀ k, 0 < a k) (ht : ∀ k, ((T k:ℝ)+1)*a k = P)
    (hw : ∀ k, ((W k:ℝ)+2)*a k = L) (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (g : GasData J R 0) (hq : ∀ j, ‖g.charge j‖^2 < 4*π) :
    let b := fun k => square (ha k) (ht k) (hw k)
    ∃ C : ℝ, 0 ≤ C ∧ ∀ k n : ℕ,
      ‖normalizedStep (b k) g ^ n‖ ≤ Real.exp (C*(n*a k)) := by
  intro b
  have hp : 0 < P := Fact.out
  obtain ⟨B,hB⟩ := (signed_limit ha ht hw hz hL g hq).bddAbove_range
  refine ⟨|B|/P,by positivity,fun k n => time_bound (b k) g ?_ n⟩
  rw [div_mul_cancel₀ _ hp.ne']
  exact (hB ⟨k,rfl⟩).trans ((le_abs_self B).trans
    ((le_add_of_nonneg_right zero_le_one).trans (Real.add_one_le_exp _)))

theorem toda_stable {a : ℕ → ℝ} {T W : ℕ → ℕ}
    (ha : ∀ k, 0 < a k) (ht : ∀ k, ((T k:ℝ)+1)*a k = P)
    (hw : ∀ k, ((W k:ℝ)+2)*a k = L) (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (α : J → Field R) (β z : ℝ) (w : J → ℝ)
    (hZ : 0 < z) (hw' : ∀ j, 0 < w j) (hα : ∀ j, ‖α j‖^2 ≤ 2)
    (hu : β^2 < 2*π) :
    let b := fun k => square (ha k) (ht k) (hw k)
    let g := background α β z w hZ hw'
    ∃ C : ℝ, 0 ≤ C ∧ ∀ k n : ℕ,
      ‖normalizedStep (b k) g ^ n‖ ≤ Real.exp (C*(n*a k)) := by
  intro b g
  apply stable_steps ha ht hw hz hL g
  intro j
  change ‖β • α j‖^2 < _
  rw [norm_smul,Real.norm_eq_abs,mul_pow,sq_abs]
  linarith [mul_le_mul_of_nonneg_left (hα j) (sq_nonneg β)]

end Toda.OS
