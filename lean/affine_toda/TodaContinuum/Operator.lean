module

public import TodaContinuum.Limit
public import TodaContinuum.MinorInverse

/-! The cyclic Fredholm series detects invertibility in one direction.
The auxiliary L² space uses the exponential measure and counting measure. -/
@[expose] public section
noncomputable section
namespace Toda.CyclicLimit
open Filter Topology MeasureTheory Matrix Toda.Modal
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

theorem good (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    {z : ℂ} (hz : z ∈ sheet h m) : Minor.Good (kernel m a ξ z) := by
  have pos (c : Particle h) : 0 < (rates h m z c).re :=
    Physical.rate_pos (Set.mem_iInter.mp hz c)
  obtain ⟨B,hb,p,q⟩ := bounded hm ha reg
  constructor
  · change Continuous (fun t : (ℝ × Fin h) × (ℝ × Fin h) =>
      Minor.kernel (rates h m) (first m a ξ) (second h) z t.1 t.2)
    simp_rw [Minor.entries]
    apply continuous_finsetSum
    intro c _
    have u : Continuous (fun t : ℝ × Fin h => second h t.1 t.2 c) := by
      apply continuous_prod_of_discrete_right.mpr
      intro i
      exact continuous_const (y := second h 0 i c)
    exact ((u.comp continuous_fst).mul (by unfold Pais.green; fun_prop)).mul
      ((first_cont hm ha reg c).comp continuous_snd)
  · let r (c : Particle h) := B * (1 / ‖2 * rates h m z c‖) * B
    have nn (c) : 0 ≤ r c := by unfold r; positivity
    refine ⟨∑ c, r c, Finset.sum_nonneg (fun c _ => nn c),?_⟩
    intro s t
    rw [kernel,Minor.entries]
    refine norm_sum_le_of_le _ fun c _ => ?_
    have g : ‖Complex.exp (-rates h m z c * |s.1 - t.1|)‖ ≤ 1 := by
      rw [Complex.norm_exp,Real.exp_le_one_iff,Complex.mul_re,Complex.ofReal_re,
        Complex.ofReal_im,mul_zero,sub_zero,Complex.neg_re]
      exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (pos c).le) (abs_nonneg _)
    rw [norm_mul,norm_mul,Pais.green,norm_div]
    exact mul_le_mul (mul_le_mul (p _ _ _) (div_le_div_of_nonneg_right g (norm_nonneg _))
      (by positivity) hb) (q _ _ _) (norm_nonneg _) (by positivity)

theorem invertible (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    {z : ℂ} (hz : z ∈ sheet h m) (nz : determinant m a ξ z ≠ 0) :
    letI := finite hm ha
    IsUnit (1 + Minor.operator (measure m a) (good hm ha reg hz)) := by
  have := finite hm ha
  let _ : MetricSpace (Fin h) := TopologicalSpace.metrizableSpaceMetric (Fin h)
  obtain ⟨_,_,_,hl,hx⟩ := Physical.quantize_all (α := ℝ × Fin h)
  exact Minor.unit hl (Eventually.of_forall hx) (good hm ha reg hz) nz

end Toda.CyclicLimit
