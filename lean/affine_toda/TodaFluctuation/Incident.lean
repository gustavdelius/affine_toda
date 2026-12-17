module

public import TodaFluctuation.Probe
public import TodaFluctuation.Linearize

/-! The linearized N+1-soliton identity for any static background. -/
@[expose] public section
noncomputable section
namespace Toda.Probe
open Complex Toda.Classical Toda.Hirota Toda.Theta
variable {N : Type*} {h : ℕ} [NeZero h] [LinearOrder N] [Fintype N]
variable (m : ℝ) (a : N → ZMod h) (ξ : N → ℂ) (b : ZMod h) (θ : ℂ)

theorem smooth_tau (φ : N → ℂ) (j : ZMod h) (t : ℝ) :
    Smooth (fun x => tauN m a φ ξ x t j) := by
  have d : deriv (fun x => tauN m a φ ξ x t j) =
      fun x => row (coeffs m a φ ξ x t) (1 * slopes (rateX m a φ)) j :=
    funext fun x => (raw_space m a φ ξ 1 x t j).deriv
  refine ⟨fun x => (raw_space m a φ ξ 1 x t j).differentiableAt, ?_⟩
  rw [d]
  exact fun x => (raw_space m a φ ξ _ x t j).differentiableAt

attribute [local instance] opt

theorem incident (ha : ∀ i, a i ≠ 0) (hb : b ≠ 0)
    (reg : Toda.Waves.Regular a 0) (cl : Clear a b θ)
    (nz : ∀ j x, background m a ξ j x ≠ 0) :
    modeEq m ((particleMass m b:ℂ)^2 - ((particleMass m b:ℂ) * cosh θ)^2)
      (background m a ξ) (signal m a ξ b θ / background m a ξ) ∧
      ∀ j, Smooth ((signal m a ξ b θ / background m a ξ) j) := by
  have ht (j) : Smooth (background m a ξ j) := by
    simpa only [at_rest] using smooth_tau m a ξ 0 j 0
  have hs (j) : Smooth (signal m a ξ b θ j) := by
    have h₁ := smooth_tau m (front b a) (front 0 ξ) (front θ 0) j 0
    simp only [separate, exp_zero, ofReal_zero, mul_zero, mul_one, one_mul] at h₁
    change Smooth (background m a ξ j + signal m a ξ b θ j) at h₁
    simpa only [add_sub_cancel_left] using smooth_sub h₁ (ht j)
  have vac : vacuumEq m (background m a ξ) := by
    intro j x
    have e := Toda.Waves.solution_of_regular m a 0 ξ ha reg x 0 j
    simpa [at_rest, Toda.Classical.bilinear] using e
  have ex (η : ℂ) : excited m (-(particleMass m b:ℂ)*sinh θ)
      (background m a ξ) (signal m a ξ b θ) (exp η) := by
    intro j x
    have hab : ∀ i, front b a i ≠ 0 := by rintro (_|i); exact hb; exact ha i
    have e := Toda.Waves.solution_of_regular m (front b a) (front θ 0) (front η ξ)
      hab (regular a b θ reg cl) x 0 j
    simp only [separate, temporal, ofReal_zero, mul_zero, exp_zero, mul_one] at e
    exact e
  have ep := ex 0
  have en := ex (Real.pi*I)
  rw [exp_zero] at ep
  rw [exp_pi_mul_I] at en
  have disp : (particleMass m b:ℂ)^2 - ((particleMass m b:ℂ) * cosh θ)^2 =
      -(-(particleMass m b:ℂ)*sinh θ)^2 := by
    linear_combination -(particleMass m b:ℂ)^2 * cosh_sq_sub_sinh_sq θ
  rw [disp]
  exact ⟨linearize ht hs nz vac ep en, fun j => smooth_div (hs j) (ht j) (nz j)⟩

end Toda.Probe
