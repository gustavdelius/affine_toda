module

public import TodaProof.Classification
public import Mathlib.Analysis.SpecialFunctions.Exp

/-! Work in mass coordinates. The unperturbed second order equations have
rates ±κ. The bound is on the perturbation of the whole matrix. -/
@[expose] public section
noncomputable section
namespace Toda.Control
open Filter Topology Toda.Domain Toda.Spectrum

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ} {k : ι → ℂ}

def remainder (V : ℝ → ι → ι → ℂ) (z : ℂ) (k : ι → ℂ) (x : ℝ) (i j : ι) : ℂ := by
  classical
  exact V x i j - if i = j then z + k i ^ 2 else 0

def Exponential (V : ℝ → ι → ι → ℂ) (z : ℂ) (k : ι → ℂ) : Prop :=
  ∃ C d : ℝ, 0 ≤ C ∧ 0 < d ∧ ∀ᶠ x : ℝ in atBot,
    ∀ i, ∑ j, ‖remainder V z k x i j‖ ≤ C * Real.exp (d*x)

theorem small (a : Exponential V z k) :
    ∃ C d b : ℝ, 0 ≤ C ∧ 0 < d ∧ b ≤ 0 ∧ C / d / d * Real.exp (d*b) < 1 ∧
      ∀ x ≤ b, ∀ i, ∑ j, ‖remainder V z k x i j‖ ≤ C * Real.exp (d*x) := by
  obtain ⟨C,d,hC,hd,h⟩ := a
  have t : Tendsto (fun x : ℝ => C / d / d * Real.exp (d*x)) atBot (𝓝 0) := by
    have u : Tendsto (fun x : ℝ => d*x) atBot atBot :=
      (tendsto_const_mul_atBot_of_pos hd).mpr tendsto_id
    simpa only [Function.comp_def, mul_zero] using
      (Real.tendsto_exp_atBot.comp u).const_mul (C/d/d)
  obtain ⟨b,hb⟩ := eventually_atBot.mp ((h.and (eventually_le_atBot (0:ℝ))).and
    (t.eventually (gt_mem_nhds zero_lt_one)))
  exact ⟨C,d,b,hC,hd,(hb b le_rfl).1.2,(hb b le_rfl).2,fun x hx => (hb x hx).1.1⟩

theorem forcing {f : FieldVec ι} (eq : op V z f = 0) {x : ℝ} {M C d : ℝ}
    (hm : 0 ≤ M) (bound : ∀ j, ‖f j x‖ ≤ M) (i : ι)
    (h : ∑ j, ‖remainder V z k x i j‖ ≤ C * Real.exp (d*x)) :
    ‖deriv (deriv (f i)) x - k i ^ 2 * f i x‖ ≤ M*C * Real.exp (d*x) := by
  classical
  have e := congrFun (congrFun eq i) x
  simp only [op, applyV, Pi.zero_apply] at e
  have r : deriv (deriv (f i)) x - k i ^ 2 * f i x =
      ∑ j, remainder V z k x i j * f j x := by
    simp [remainder, sub_mul, Finset.sum_sub_distrib, ite_mul]
    linear_combination -e
  rw [r, mul_assoc]
  refine (norm_sum_le _ _).trans (le_trans ?_ (mul_le_mul_of_nonneg_left h hm))
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro j _
  rw [norm_mul, mul_comm M]
  exact mul_le_mul_of_nonneg_left (bound j) (norm_nonneg _)

end Toda.Control
