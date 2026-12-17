module

public import Mathlib.Topology.ContinuousMap.Weierstrass
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
public import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.MeasureTheory.Measure.OpenPos
public import Mathlib.Tactic.Linarith

/-! Laplace data on a shifted integer lattice give all polynomial moments
in the variable exp(-t), and hence all bounded continuous tests. -/
@[expose] public section
noncomputable section
namespace Toda.Laplace
open Filter Topology MeasureTheory Set

abbrev ν : Measure ℝ := volume.restrict (Ioi (0 : ℝ))

def Moments (f : ℝ → ℝ) : Prop :=
  ∀ n : ℕ, Integrable (fun t => Real.exp (-t)^n * f t) ν ∧
    (∫ t, Real.exp (-t)^n * f t ∂ν) = 0

variable {f : ℝ → ℝ}

theorem Moments.poly (h : Moments f) (p : Polynomial ℝ) :
    Integrable (fun t => p.eval (Real.exp (-t)) * f t) ν ∧
    (∫ t, p.eval (Real.exp (-t)) * f t ∂ν) = 0 := by
  induction p using Polynomial.induction_on' with
  | add p q a b =>
    simp only [Polynomial.eval_add,add_mul]
    exact ⟨a.1.add b.1, by rw [integral_add a.1 b.1,a.2,b.2,add_zero]⟩
  | monomial n a =>
    simp only [Polynomial.eval_monomial,mul_assoc]
    exact ⟨(h n).1.const_mul a, by rw [integral_const_mul,(h n).2,mul_zero]⟩

theorem Moments.test (h : Moments f) {φ : ℝ → ℝ} (c : Continuous φ)
    {B : ℝ} (b : ∀ x, |φ x| ≤ B) :
    Integrable (fun t => φ (Real.exp (-t)) * f t) ν ∧
    (∫ t, φ (Real.exp (-t)) * f t ∂ν) = 0 := by
  have i : Integrable f ν := by simpa using (h 0).1
  have u : Integrable (fun t => φ (Real.exp (-t)) * f t) ν :=
    i.bdd_mul (c.comp (Real.continuous_exp.comp continuous_id.neg)).aestronglyMeasurable
      (c := B) (Eventually.of_forall fun t => by simpa using b (Real.exp (-t)))
  refine ⟨u,norm_le_zero_iff.mp ?_⟩
  have l : Tendsto (fun ε : ℝ => ε * ∫ t, ‖f t‖ ∂ν) (𝓝[>] 0) (𝓝 0) := by
    have v : Tendsto (fun ε : ℝ => ε) (𝓝[>] 0) (𝓝 0) := nhdsWithin_le_nhds
    simpa using v.mul_const (∫ t, ‖f t‖ ∂ν)
  apply ge_of_tendsto l
  filter_upwards [self_mem_nhdsWithin] with ε he
  obtain ⟨p,hp⟩ := exists_polynomial_near_of_continuousOn 0 1 φ c.continuousOn ε he
  obtain ⟨j,z⟩ := h.poly p
  rw [← sub_zero (∫ t, φ (Real.exp (-t)) * f t ∂ν),← z,← integral_sub u j,
    ← integral_const_mul]
  refine norm_integral_le_of_norm_le (i.norm.const_mul _) ?_
  filter_upwards [ae_restrict_mem (μ := volume) (measurableSet_Ioi (a := (0:ℝ)))] with t ht
  have q := hp (Real.exp (-t))
    ⟨(Real.exp_pos _).le,Real.exp_le_one_iff.mpr (neg_nonpos.mpr (le_of_lt (mem_Ioi.mp ht)))⟩
  rw [← sub_mul,norm_mul,Real.norm_eq_abs,abs_sub_comm]
  exact mul_le_mul_of_nonneg_right q.le (norm_nonneg _)

end Toda.Laplace
