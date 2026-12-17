module

public import TodaContinuum.PhysicalDecay
public import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap

/-! The exact perturbation is a bounded continuous multiplier against a
finite positive measure with full support. The measure depends only on
the soliton mass, not on the shift or the spectral parameter. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Toda.Classical Toda.Cyclic Toda.Probe Complex Filter Topology
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

open MeasureTheory

def density (d x : ℝ) := Real.exp (-(d * |x|))
def μ (d : ℝ) : Measure ℝ := volume.withDensity (fun x => ENNReal.ofReal (density d x))

theorem density_pos (d x : ℝ) : 0 < density d x := Real.exp_pos _

theorem measurable_density (d : ℝ) : Measurable (fun x => ENNReal.ofReal (density d x)) :=
  (show Continuous (density d) by unfold density; fun_prop).measurable.ennreal_ofReal

theorem finite {d : ℝ} (hd : 0 < d) : IsFiniteMeasure (μ d) :=
  isFiniteMeasure_withDensity_ofReal (exp_envelope hd).hasFiniteIntegral

theorem equivalent (d : ℝ) {p : ℝ → Prop} : (∀ᵐ x ∂μ d, p x) ↔ ∀ᵐ x, p x := by
  rw [μ,ae_withDensity_iff (measurable_density d)]
  have n (x) : ENNReal.ofReal (density d x) ≠ 0 := (ENNReal.ofReal_pos.mpr (density_pos d x)).ne'
  exact ⟨fun h => h.mono fun x hx => hx (n x), fun h => h.mono fun _ hx _ => hx⟩

theorem integral (d : ℝ) (f : ℝ → ℂ) :
    (∫ x, f x ∂μ d) = ∫ x, (density d x : ℂ) * f x := by
  rw [μ,integral_withDensity_eq_integral_toReal_smul (measurable_density d)
    (Eventually.of_forall fun _ => ENNReal.ofReal_lt_top)]
  simp only [ENNReal.toReal_ofReal (density_pos _ _).le,Complex.real_smul]

def U (m : ℝ) (a : ZMod h) (ξ : ℂ) (x : ℝ) (i j : ZMod h) : ℂ :=
  (Real.exp (particleMass m a * |x|) : ℂ) * delta m a ξ i j x

theorem factor (m : ℝ) (a : ZMod h) (ξ : ℂ) (x : ℝ) (i j : ZMod h) :
    delta m a ξ i j x = (density (particleMass m a) x : ℂ) * U m a ξ x i j := by
  rw [U,density,← mul_assoc,← ofReal_mul,← Real.exp_add,neg_add_cancel,Real.exp_zero,ofReal_one,one_mul]

theorem continuous_U (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (i j : ZMod h) : Continuous (fun x => U m a ξ x i j) := by
  unfold U delta
  exact Continuous.mul (by fun_prop) (((potential hm ha reg).cont i j).sub continuous_const)

theorem bounded_U (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ x i j, ‖U m a ξ x i j‖ ≤ C := by
  obtain ⟨C,c,hC⟩ := full_bound hm ha reg
  refine ⟨C,c,fun x i j => ?_⟩
  have e := hC i j x
  rw [factor,norm_mul,Complex.norm_real,Real.norm_of_nonneg (density_pos _ _).le,mul_comm] at e
  exact le_of_mul_le_mul_right e (density_pos _ _)

theorem integral_factor (m : ℝ) (a : ZMod h) (ξ : ℂ) (i j : ZMod h) (f : ℝ → ℂ) :
    (∫ x, delta m a ξ i j x * f x) = ∫ x, U m a ξ x i j * f x ∂μ (particleMass m a) := by
  rw [integral]
  simp only [factor,mul_assoc]

end Toda.Physical
