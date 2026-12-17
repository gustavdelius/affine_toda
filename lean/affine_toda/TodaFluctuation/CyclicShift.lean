module

public import TodaFluctuation.FoldProfile
public import TodaAnalysis.Schrodinger
public import Mathlib.MeasureTheory.Group.Measure

/-! A nonzero finite limit cannot be cancelled in L² by any finite
sum of real exponentials with positive rates. Finite differences
handle repeated rates without imposing linear independence. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Folded Filter Topology MeasureTheory Complex Set
variable {r : ℝ → ℂ} {z : ℂ}

theorem nonzero_tail (hr : Tendsto r atTop (𝓝 z)) (hz : z ≠ 0) :
    ¬ MemLp r 2 volume := by
  intro h
  have pos : 0 < ‖z‖ / 2 := half_pos (norm_pos_iff.mpr hz)
  obtain ⟨A,hA⟩ := eventually_atTop.mp (hr.norm.eventually
    (lt_mem_nhds (show ‖z‖ / 2 < ‖z‖ from half_lt_self (norm_pos_iff.mpr hz))))
  let μ := volume.restrict (Ioi A)
  have ll : MemLp r 2 μ := h.restrict _
  have cc : MemLp (fun _ : ℝ => ‖z‖ / 2) 2 μ := by
    apply ll.of_le aestronglyMeasurable_const
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    rw [Real.norm_of_nonneg pos.le]
    exact (hA x (le_of_lt hx)).le
  have lt := ((memLp_const_iff (by norm_num) (by norm_num)).mp cc).resolve_left pos.ne'
  simp [μ, Measure.restrict_apply, Real.volume_Ioi] at lt

private theorem shift (p x : ℝ) : R p (x+1) = R p 1 * R p x := by
  rw [R, R, R, ← Complex.exp_add, ofReal_add, add_comm (x:ℂ), mul_add]

private theorem shift_ne {p : ℝ} (hp : 0 < p) : 1 - R p 1 ≠ 0 := by
  apply sub_ne_zero.mpr
  rw [R, ofReal_one, mul_one, ← ofReal_exp, ← ofReal_one, Ne, ofReal_inj]
  exact (Real.one_lt_exp_iff.mpr hp).ne

theorem no_exponential_sum {ι : Type*} (s : Finset ι) (K : ι → ℝ) (b : ι → ℂ)
    (hK : ∀ i, 0 < K i) (hr : Tendsto r atTop (𝓝 z)) (hz : z ≠ 0) :
    ¬ MemLp (fun x => r x + ∑ i ∈ s, b i * R (K i) x) 2 volume := by
  classical
  induction s using Finset.induction_on generalizing b r z with
  | empty =>
    simp only [Finset.sum_empty, add_zero]
    exact nonzero_tail hr hz
  | @insert j s hj ih =>
    intro h
    let u := R (K j) 1
    let t := fun x => r (x+1) - u * r x
    let a := fun i => (R (K i) 1 - u) * b i
    have ht : Tendsto t atTop (𝓝 ((1-u)*z)) := by
      rw [sub_mul, one_mul]
      exact (hr.comp (tendsto_atTop_add_const_right _ 1 tendsto_id)).sub (hr.const_mul u)
    apply ih a ht (mul_ne_zero (shift_ne (hK j)) hz)
    have v := (h.comp_measurePreserving (measurePreserving_add_right volume 1)).sub (h.const_mul u)
    have e : (fun x => t x + ∑ i ∈ s, a i * R (K i) x) =
        (fun x => r (x+1) + ∑ i ∈ insert j s, b i * R (K i) (x+1)) -
        (fun x => u * (r x + ∑ i ∈ insert j s, b i * R (K i) x)) := by
      funext x
      have v₁ : (∑ i ∈ s, a i * R (K i) x) =
          (∑ i ∈ s, b i * R (K i) (x+1)) - u * (∑ i ∈ s, b i * R (K i) x) := by
        rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [shift]
        unfold a
        ring
      rw [v₁, Pi.sub_apply, Finset.sum_insert hj, Finset.sum_insert hj, shift (K j)]
      unfold t u
      ring
    rw [e]
    exact v

end Toda.Cyclic
