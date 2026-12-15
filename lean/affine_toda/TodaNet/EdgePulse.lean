module

public import TodaContinuum.Jordan
public import TodaContinuum.PhysicalDecay
public import Mathlib.Analysis.Calculus.ContDiff.Deriv
public import Mathlib.Analysis.Normed.Ring.Finite

/-! A scalar packet times a cyclic Fourier mode. The nonconstant
channels have zero total amplitude even after applying the perturbation. -/
@[expose] public section
noncomputable section
namespace Toda.SimpleNet
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.WeakDomain
open Toda.Classical (wave wave_mem particleMass)
variable {n : ℕ} [NeZero n] {m : ℝ} {a b : ZMod n} {ξ : ℂ}

theorem wave_norm (b i : ZMod n) : ‖wave b i‖ = 1 := by
  unfold wave
  exact AddChar.norm_apply _ _

def pulse (b : ZMod n) (f : ℝ → ℂ) (i : ZMod n) := wave b i • f

def scatter (m : ℝ) (a b : ZMod n) (ξ : ℂ) (i : ZMod n) (x : ℝ) :=
  ∑ j, Physical.delta m a ξ i j x * wave b j

theorem scatter_eq (m : ℝ) (a b : ZMod n) (ξ : ℂ) (i : ZMod n) (x : ℝ) :
    scatter m a b ξ i x = (∑ j, Regular.matrix m a ξ x i j * wave b j) -
      (particleMass m b : ℂ)^2 * wave b i := by
  simp only [scatter,Physical.delta,sub_mul,Finset.sum_sub_distrib,Physical.eigen]

theorem scatter_sum (m : ℝ) (a : ZMod n) (hb : b ≠ 0) (ξ : ℂ) (x : ℝ) :
    ∑ i, scatter m a b ξ i x = 0 := by
  have h : ∑ i, wave b i = 0 := wave_mem hb
  simp only [scatter_eq,Finset.sum_sub_distrib,← Finset.mul_sum,h,mul_zero,sub_zero]
  rw [Finset.sum_comm]
  simp only [← Finset.sum_mul,Physical.col_sum,zero_mul,Finset.sum_const_zero]

theorem pulse_diff {f : ℝ → ℂ} (cf : ContDiff ℝ 2 f) (b i : ZMod n) :
    Differentiable ℝ (pulse b f i) ∧ Differentiable ℝ (deriv (pulse b f i)) ∧
    Continuous (deriv (deriv (pulse b f i))) ∧
    deriv (deriv (pulse b f i)) = wave b i • deriv (deriv f) := by
  have h₁ : ContDiff ℝ 1 (deriv f) := ContDiff.deriv' (n := 1) cf
  have d := cf.differentiable (by norm_num)
  have e := h₁.differentiable one_ne_zero
  have l : deriv (pulse b f i) = wave b i • deriv f :=
    funext fun y => deriv_const_smul _ (d y)
  have r : deriv (deriv (pulse b f i)) = wave b i • deriv (deriv f) := by
    rw [l]
    exact funext fun y => deriv_const_smul _ (e y)
  refine ⟨d.const_smul _,?_,?_,r⟩
  · rw [l]
    exact e.const_smul _
  · rw [r]
    exact (ContDiff.deriv' (n := 0) h₁).continuous.const_smul _

theorem pulse_op (m : ℝ) (a b : ZMod n) (ξ : ℂ) (k : ℝ) {f : ℝ → ℂ}
    (cf : ContDiff ℝ 2 f) (i : ZMod n) :
    op (Regular.matrix m a ξ) (↑(particleMass m b ^ 2 + k ^ 2 : ℝ)) (pulse b f) i =
      (fun x => scatter m a b ξ i x * f x) -
        wave b i • (fun x => deriv (deriv f) x + (k : ℂ)^2 * f x) := by
  funext x
  rw [op,(pulse_diff cf b i).2.2.2]
  simp only [applyV,pulse,Pi.smul_apply,smul_eq_mul,Pi.sub_apply,scatter_eq,
    Complex.ofReal_add,Complex.ofReal_pow,← mul_assoc,← Finset.sum_mul]
  ring

end Toda.SimpleNet
