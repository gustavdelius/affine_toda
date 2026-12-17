module

public import TodaContinuum.Physical
public import TodaResolvent.AnalyticEstimates

/-! The cyclic perturbation has an exponential moment on the whole line.
The critical decay exponent is the soliton species mass. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Toda.Classical Toda.Cyclic Toda.Probe Complex Filter Topology
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

open MeasureTheory Set

def delta (m : ℝ) (a : ZMod h) (ξ : ℂ) (i j : ZMod h) (x : ℝ) :=
  Regular.matrix m a ξ x i j - free h m i j

theorem weighted_bound (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (i j : ZMod h) :
    ∃ C : ℝ, ∀ x, ‖(Real.exp (particleMass m a * |x|) : ℂ) * delta m a ξ i j x‖ ≤ C := by
  have u := coeff_limit m a ξ i j (v := fun x k => (single m a ξ k x)⁻¹)
    (u := fun _ => 1) (inv_left hm ha ξ)
  have v := coeff_limit m a ξ i j
    (v := fun x k => (Real.exp (particleMass m a*x):ℂ) * (single m a ξ k x)⁻¹)
    (u := fun k => exp (-ξ) * wave (-a) k) (inv_scaled hm ha ξ)
  have c : Continuous (delta m a ξ i j) := ((potential hm ha reg).cont i j).sub continuous_const
  refine Domain.bounded (Continuous.mul (by fun_prop) c) (u.congr' ?_) (v.congr' ?_)
  · filter_upwards [eventually_le_atBot (0:ℝ)] with x hx
    rw [delta,left_factor reg,abs_of_nonpos hx,← mul_assoc,← ofReal_mul,← Real.exp_add,mul_neg,
      neg_add_cancel,Real.exp_zero,ofReal_one,one_mul]
  · filter_upwards [eventually_ge_atTop (0:ℝ)] with x hx
    rw [delta,right_factor reg,abs_of_nonneg hx,← mul_assoc,← ofReal_mul,← Real.exp_add,neg_mul,
      add_neg_cancel,Real.exp_zero,ofReal_one,one_mul]

theorem full_bound (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ i j x, ‖delta m a ξ i j x‖ ≤ C * Real.exp (-(particleMass m a * |x|)) := by
  choose K k using weighted_bound hm ha reg
  have p (i j) : 0 ≤ K i j := le_trans (norm_nonneg _) (k i j 0)
  refine ⟨∑ i, ∑ j, K i j, Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => p _ _,?_⟩
  intro i j x
  have e := k i j x
  rw [norm_mul,Complex.norm_real,Real.norm_of_nonneg (Real.exp_pos _).le,mul_comm] at e
  rw [Real.exp_neg,← div_eq_mul_inv,le_div_iff₀ (Real.exp_pos _)]
  exact e.trans ((Finset.single_le_sum (f := K i) (fun l _ => p _ l) (Finset.mem_univ j)).trans
    (Finset.single_le_sum (f := fun t => ∑ l, K t l)
      (fun t _ => Finset.sum_nonneg fun l _ => p _ _) (Finset.mem_univ i)))

theorem exp_envelope {r : ℝ} (hr : 0 < r) :
    Integrable (fun x : ℝ => Real.exp (-(r * |x|))) := by
  rw [← integrableOn_univ,← Iic_union_Ioi (a := (0:ℝ)),integrableOn_union]
  constructor
  · refine (integrableOn_exp_mul_Iic hr 0).congr ?_
    filter_upwards [ae_restrict_mem measurableSet_Iic] with x hx
    rw [abs_of_nonpos hx,mul_neg,neg_neg]
  · refine (integrableOn_exp_mul_Ioi (neg_neg_of_pos hr) 0).congr ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    rw [abs_of_pos (show 0 < x from hx),neg_mul]

theorem moment (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    {s : ℝ} (hs : s < particleMass m a) (i j : ZMod h) :
    Integrable (fun x => Real.exp (s * |x|) * ‖delta m a ξ i j x‖) := by
  obtain ⟨C,_,b⟩ := full_bound hm ha reg
  have c : Continuous (delta m a ξ i j) := ((potential hm ha reg).cont i j).sub continuous_const
  refine ((exp_envelope (sub_pos.mpr hs)).const_mul C).mono'
    (Continuous.aestronglyMeasurable (by fun_prop)) ?_
  filter_upwards with x
  rw [Real.norm_of_nonneg (by positivity),sub_mul,neg_sub,sub_eq_add_neg,Real.exp_add,
    mul_left_comm]
  exact mul_le_mul_of_nonneg_left (b i j x) (Real.exp_pos _).le

end Toda.Physical
