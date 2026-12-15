module

public import TodaFluctuation.CyclicShift
public import TodaFluctuation.FoldDecay

/-! The folded threshold tail cannot be corrected by a finite sum of
the specified homogeneous Hirota profiles. The assertion that these
profiles span the whole left-decaying space is a separate hypothesis. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Folded Filter Topology MeasureTheory Complex

def correction (μ k : ℝ) (A B C c d : ℂ) (x : ℝ) :=
  R k x * (A + B * R μ x + C * R μ x ^ 2) / tau c d μ x

private theorem R_sub (k μ x : ℝ) : R (k-μ) x = R k x / R μ x := by
  simp only [R, ofReal_sub, sub_mul, Complex.exp_sub]

private theorem remainder {μ k : ℝ} (hm : 0 < μ) (hk : k ≤ μ) (A B C c : ℂ)
    {d : ℂ} (hd : d ≠ 0) (top : k = μ → B = 0 ∧ C = 0) :
    Tendsto (fun x => correction μ k A B C c d x - C/d * R k x) atTop (𝓝 0) := by
  have small {p : ℝ} (hp : p < 0) : Tendsto (R p) atTop (𝓝 0) := by
    simpa only [neg_neg] using R_right (neg_pos.mpr hp)
  have s : Tendsto (fun x => R (k-μ) x * (B - c*(C/d))) atTop (𝓝 0) := by
    rcases hk.eq_or_lt with e|e
    · obtain ⟨hB,hC⟩ := top e
      simp [hB,hC]
    · simpa only [zero_mul] using! (small (sub_neg.mpr e)).mul_const (B - c*(C/d))
  have t := (small (show k-μ-μ < 0 by linarith)).mul_const (A-C/d)
  have u := rev_right hm c d
  have v := (t.add s).div u hd
  rw [zero_mul, zero_add, zero_div] at v
  apply v.congr'
  filter_upwards [u.eventually_ne hd] with x hx
  have n : tau c d μ x ≠ 0 := by
    rw [rev_eq] at hx
    exact fun e => hx (by rw [e, zero_div])
  rw [Pi.div_apply, correction, rev_eq, R_sub, R_sub]
  field_simp [R_ne]
  unfold tau
  ring

theorem no_correction {ι : Type*} [Fintype ι] {r : ℝ → ℂ} {z : ℂ} {μ : ℝ}
    (K : ι → ℝ) (A B C c d : ι → ℂ) (hm : 0 < μ) (hK : ∀ i, 0 < K i)
    (hle : ∀ i, K i ≤ μ) (hd : ∀ i, d i ≠ 0)
    (top : ∀ i, K i = μ → B i = 0 ∧ C i = 0)
    (hr : Tendsto r atTop (𝓝 z)) (hz : z ≠ 0) :
    ¬ MemLp (fun x => r x + ∑ i, correction μ (K i) (A i) (B i) (C i) (c i) (d i) x)
      2 volume := by
  have t := tendsto_finsetSum Finset.univ (fun i _ =>
    remainder hm (hle i) (A i) (B i) (C i) (c i) (hd i) (top i))
  rw [Finset.sum_const_zero] at t
  have u := hr.add t
  rw [add_zero] at u
  have g := no_exponential_sum Finset.univ K (fun i => C i / d i) hK u hz
  simpa only [Pi.add_apply, Finset.sum_sub_distrib, add_assoc,
    sub_add_cancel] using! g

end Toda.Cyclic
