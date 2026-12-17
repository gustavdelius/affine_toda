module

public import TodaResolvent.PaisStability
public import TodaResolvent.PaisLimit

/-! Stability of the four ordinary quadrature moments at the cut, from
consistency of the integral equations evaluated on trial columns. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Finset
variable {C : Type*} [Fintype C] {κ : C → ℂ}
    {m : Grid C} {M ε : ℝ}

structure Trial (κ : C → ℂ) (m : Grid C) (M ε : ℝ) where
  Y : Matrix (Fin m.n) C ℂ
  Z : Matrix C (Fin m.n) ℂ
  p : Fin m.n → ℝ
  q : Fin m.n → ℝ
  pe : ∀ i, 0 ≤ p i
  qe : ∀ i, 0 ≤ q i
  small : 0 ≤ ε
  bound : ∑ i, p i * q i ≤ M
  scale : ∀ i j, ‖lower κ m.x m.P m.Q i j‖ ≤ p i * q j
  errL : ∀ i b, ‖((1+lower κ m.x m.P m.Q)*Y - incoming κ m.x m.P : Matrix (Fin m.n) C ℂ) i b‖ ≤ p i * ε
  errR : ∀ b i, ‖(Z*(1+lower κ m.x m.P m.Q) - outgoing κ m.x m.Q : Matrix C (Fin m.n) ℂ) b i‖ ≤ q i * ε
  readL : ∀ r ∈ ({m.x,-m.x} : Set (Fin m.n → ℝ)), ∀ b,
    ∑ i, ‖(outgoing κ r m.Q * west m.x) b i‖ * p i ≤ M
  readR : ∀ r ∈ ({m.x,-m.x} : Set (Fin m.n → ℝ)), ∀ b,
    ∑ i, ‖(east m.x * incoming κ r m.P) i b‖ * q i ≤ M

variable (t : Trial κ m M ε)

theorem left_error (i : Fin m.n) (b : C) :
    ‖t.Y i b - solve κ m.x m.P m.Q i b‖ ≤ t.p i * (ε * Real.exp M) :=
  stability (strict κ m.x m.P m.Q) t.scale t.pe t.qe t.small t.bound
    (solve_eq κ m.x m.P m.Q) t.errL i b

theorem right_error (b : C) (i : Fin m.n) :
    ‖t.Z b i - dual κ m.x m.P m.Q b i‖ ≤ t.q i * (ε * Real.exp M) := by
  have lo (j l) (h : -m.x j ≤ -m.x l) :
      (lower κ m.x m.P m.Q)ᵀ j l = 0 :=
    strict κ m.x m.P m.Q l j (neg_le_neg_iff.mp h)
  have scale (j l) : ‖(lower κ m.x m.P m.Q)ᵀ j l‖ ≤ t.q j * t.p l := by
    rw [mul_comm]
    exact t.scale _ _
  have hm : ∑ j, t.q j * t.p j ≤ M := by
    simp_rw [mul_comm (t.q _)]
    exact t.bound
  have eq : (1+(lower κ m.x m.P m.Q)ᵀ)*(dual κ m.x m.P m.Q)ᵀ =
      (outgoing κ m.x m.Q)ᵀ := by
    simpa using congrArg Matrix.transpose (dual_eq κ m.x m.P m.Q)
  refine stability (x := fun j => -m.x j) (Y₀ := t.Zᵀ) lo scale t.qe t.pe t.small hm eq ?_ i b
  intro j c
  have r := t.errR c j
  have u : (1+(lower κ m.x m.P m.Q)ᵀ)*t.Zᵀ - (outgoing κ m.x m.Q)ᵀ =
      (t.Z*(1+lower κ m.x m.P m.Q) - outgoing κ m.x m.Q)ᵀ := by simp
  rw [u,transpose_apply]
  exact r

private theorem sum_error {I : Type*} [Fintype I] (a v u : I → ℂ) (w : I → ℝ)
    (he : 0 ≤ ε) (h : ∑ i, ‖a i‖ * w i ≤ M)
    (e : ∀ i, ‖v i - u i‖ ≤ w i * (ε * Real.exp M)) :
    ‖(∑ i, a i * v i) - ∑ i, a i * u i‖ ≤ M * (ε * Real.exp M) := by
  rw [← Finset.sum_sub_distrib]
  refine (norm_sum_le _ _).trans (le_trans ?_
    (mul_le_mul_of_nonneg_right h (mul_nonneg he (Real.exp_pos _).le)))
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [← mul_sub,norm_mul,mul_assoc]
  exact mul_le_mul_of_nonneg_left (e i) (norm_nonneg _)

theorem moment_left {r : Fin m.n → ℝ} (hr : r ∈ ({m.x,-m.x} : Set (Fin m.n → ℝ))) (b c : C) :
    ‖(outgoing κ r m.Q * west m.x * t.Y) b c -
      (outgoing κ r m.Q * west m.x * solve κ m.x m.P m.Q) b c‖ ≤ M * (ε * Real.exp M) := by
  rw [Matrix.mul_apply, Matrix.mul_apply]
  exact sum_error _ _ _ _ t.small (t.readL r hr b) (fun i => left_error t i c)

theorem moment_right {r : Fin m.n → ℝ} (hr : r ∈ ({m.x,-m.x} : Set (Fin m.n → ℝ))) (b c : C) :
    ‖(t.Z * east m.x * incoming κ r m.P) b c -
      (dual κ m.x m.P m.Q * east m.x * incoming κ r m.P) b c‖ ≤ M * (ε * Real.exp M) := by
  rw [Matrix.mul_assoc, Matrix.mul_assoc (dual _ _ _ _), Matrix.mul_apply, Matrix.mul_apply]
  simp_rw [mul_comm (t.Z b _), mul_comm (dual κ m.x m.P m.Q b _)]
  exact sum_error _ _ _ _ t.small (t.readR r hr c) (right_error t b)

end Toda.Pais
