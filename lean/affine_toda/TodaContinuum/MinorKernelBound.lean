module

public import TodaContinuum.MinorKernel
public import TodaContinuum.Series

/-! Uniform domination on a spectral neighbourhood from bounded factors and
positive channel rates. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory
variable {C F : Type*} [Fintype C] [DecidableEq C]
  {κ : ℂ → C → ℂ} {U : Set ℂ} {V₁ : ℝ → Matrix C F ℂ} {V₂ : ℝ → Matrix F C ℂ}
variable {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → ℝ × F}

theorem kernel_bound (hd : ∀ c, DifferentiableOn ℂ (fun z => κ z c) U)
    (hk : ∀ z ∈ U, ∀ c, 0 < (κ z c).re)
    {B : ℝ} (hb : 0 ≤ B)
    (bp : ∀ n i c, ‖V₂ (x n i).1 (x n i).2 c‖ ≤ B)
    (bq : ∀ n i c, ‖V₁ (x n i).1 c (x n i).2‖ ≤ B) :
    ∀ z ∈ U, ∃ D : ℝ, 0 ≤ D ∧ ∀ᶠ w in 𝓝[U] z, ∀ n i j,
      ‖kernel κ V₁ V₂ w (x n i) (x n j)‖ ≤ D := by
  intro z hz
  let r (c : C) := 1 / ‖2 * κ z c‖ + 1
  have p (c : C) : 0 ≤ r c := by unfold r; positivity
  have e : ∀ᶠ w in 𝓝[U] z, ∀ c, 1 / ‖2 * κ w c‖ ≤ r c := by
    refine eventually_all.mpr fun c => ?_
    have t : ContinuousWithinAt (fun w => 1 / ‖2 * κ w c‖) U z :=
      continuousWithinAt_const.div (continuousWithinAt_const.mul ((hd c).continuousOn z hz)).norm
        (norm_ne_zero_iff.mpr (nonzero (hk z hz c)))
    exact (t.tendsto.eventually (gt_mem_nhds (show 1 / ‖2 * κ z c‖ < r c from
      lt_add_one _))).mono fun _ h => le_of_lt h
  refine ⟨∑ c, B * r c * B, Finset.sum_nonneg fun c _ =>
    mul_nonneg (mul_nonneg hb (p c)) hb, ?_⟩
  filter_upwards [e,self_mem_nhdsWithin] with w hw hwu
  intro n i j
  rw [entries]
  refine norm_sum_le_of_le _ fun c _ => ?_
  have g : ‖Complex.exp (-κ w c * |(x n i).1 - (x n j).1|)‖ ≤ 1 := by
    rw [Complex.norm_exp,Real.exp_le_one_iff,Complex.mul_re,Complex.ofReal_re,
      Complex.ofReal_im,mul_zero,sub_zero,Complex.neg_re]
    exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (hk w hwu c).le) (abs_nonneg _)
  simp only [norm_mul,Pais.green,norm_div]
  have u := (div_le_div_of_nonneg_right g (norm_nonneg _)).trans (hw c)
  rw [norm_mul] at u
  exact mul_le_mul (mul_le_mul (bp n i c) u (by positivity) hb)
    (bq n j c) (norm_nonneg _) (mul_nonneg hb (p c))

theorem mesh_eq {k : ℕ} (κ : ℂ → C → ℂ) (V₁ : ℝ → Matrix C F ℂ)
    (V₂ : ℝ → Matrix F C ℂ) (s : Fin k → ℝ × F) (w : Fin k → ℝ) (z : ℂ) :
    Pais.sampled (κ z) (Pais.nystrom V₁ V₂ (fun i => (s i).1) (fun i => (s i).2)
      (fun i => (w i : ℂ))) =
    (1 + weighted (Fredholm.sample (kernel κ V₁ V₂ z) s) w).det := by
  unfold Pais.sampled
  rw [Pais.sampled_kernel]
  rfl

end Toda.Minor
