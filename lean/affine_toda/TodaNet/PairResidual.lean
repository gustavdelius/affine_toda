module

public import TodaContinuum.PhysicalDecay
public import Mathlib.MeasureTheory.Function.L2Space

/-! Multiplying a bounded cut-off channel by the perturbation gives an
L² residual with a norm bound independent of the cut-off. -/
@[expose] public section
noncomputable section
namespace Toda.TestNet
open Toda.Classical Filter MeasureTheory
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

theorem envelope {r : ℝ} (hr : 0 < r) :
    MemLp (fun x : ℝ => Real.exp (-(r * |x|))) 2 volume := by
  have c : Continuous (fun x : ℝ => Real.exp (-(r * |x|))) := by fun_prop
  apply (memLp_two_iff_integrable_sq c.aestronglyMeasurable).mpr
  refine (Physical.exp_envelope (show 0 < 2*r by positivity)).congr ?_
  filter_upwards with x
  rw [sq,← Real.exp_add]
  congr 1
  ring

theorem residual (hm : 0 < m) (ha : a ≠ 0)
    (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) (b : ZMod h) :
    ∃ C : ℝ, ∀ (f : ℝ → ℂ), Continuous f → (∀ x, ‖f x‖ ≤ 1) → ∀ i : ZMod h,
      ∃ p : MemLp (fun x => (∑ j, Physical.delta m a ξ i j x * wave b j) * f x) 2 volume,
        ‖p.toLp _‖ ≤ C := by
  obtain ⟨D,_,d⟩ := Physical.full_bound hm ha reg
  let E (x : ℝ) := Real.exp (-(particleMass m a * |x|))
  let A := ∑ j, D * ‖wave b j‖
  have q : MemLp (fun x => A * E x) 2 volume :=
    (envelope (particle_positive ha hm)).const_mul A
  refine ⟨‖q.toLp _‖,?_⟩
  intro f cf bf i
  let F (x : ℝ) := (∑ j, Physical.delta m a ξ i j x * wave b j) * f x
  have c : Continuous F := by
    unfold F
    refine Continuous.mul (continuous_finsetSum _ fun j _ => ?_) cf
    have cj : Continuous (Physical.delta m a ξ i j) :=
      ((Physical.potential hm ha reg).cont i j).sub continuous_const
    exact cj.mul continuous_const
  have bd (x : ℝ) : ‖F x‖ ≤ A * E x := by
    unfold F A
    rw [norm_mul,Finset.sum_mul]
    refine (mul_le_of_le_one_right (norm_nonneg _) (bf x)).trans (norm_sum_le_of_le _ ?_)
    intro j _
    rw [norm_mul, mul_right_comm D]
    exact mul_le_mul_of_nonneg_right (d i j x) (norm_nonneg _)
  have p : MemLp F 2 volume := q.mono' c.aestronglyMeasurable (Eventually.of_forall bd)
  refine ⟨p,Lp.norm_le_norm_of_ae_le ?_⟩
  filter_upwards [p.coeFn_toLp,q.coeFn_toLp] with x u v
  rw [u,v,Real.norm_eq_abs]
  exact (bd x).trans (le_abs_self _)

end Toda.TestNet
