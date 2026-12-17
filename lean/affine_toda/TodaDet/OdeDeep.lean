module

public import TodaNet.PairSwap

/-! At sufficiently large negative energies the channel decay rates are
positive, avoid all poles, and fit in a common mass-controlled interval. -/
@[expose] public section
noncomputable section
namespace Toda.DeepDet
open Filter Toda.CyclicLimit Toda.Classical

variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h}

theorem deep (hm : 0 < m) (ha : a ≠ 0) :
    ∀ᶠ t : ℝ in atTop, ∃ (R : ℝ) (k : Particle h → ℝ),
      (∀ i : Particle h, Regular.rate m i.val (-(t:ℂ)) = ↑(k i)) ∧
      (∀ i : Particle h, Regular.rate m i.val (-(t:ℂ)) ≠ Cyclic.pole m a i.val) ∧
      (∀ i, 0 < k i) ∧ ∀ i, |k i - R| ≤ particleMass m a / 4 := by
  let d := particleMass m a / 4
  have hd : 0 < d := div_pos (particle_positive ha hm) (by norm_num)
  let B (i : Particle h) := particleMass m i.val ^ 2
  have T (i : Particle h) : ∀ᶠ t : ℝ in atTop,
      Cyclic.pole m a i.val < Real.sqrt t ∧ B i / d ≤ Real.sqrt t :=
    Real.tendsto_sqrt_atTop.eventually ((eventually_gt_atTop _).and (eventually_ge_atTop _))
  filter_upwards [eventually_gt_atTop (0:ℝ),eventually_all.mpr T] with t ht big
  let k (i : Particle h) := Real.sqrt (B i + t)
  have p (i) : 0 < k i := by unfold k B; positivity
  have q (i) : Real.sqrt t ≤ k i := Real.sqrt_le_sqrt (le_add_of_nonneg_left (sq_nonneg _))
  have u (i) : k i ^ 2 = B i + t := Real.sq_sqrt (by unfold B; positivity)
  have e (i) : Regular.rate m i.val (-(t:ℂ)) = ↑(k i) := by
    refine PairNet.rate_of_energy (p i) ?_
    rw [u,← Complex.ofReal_neg]
    unfold B
    congr 1
    ring
  refine ⟨Real.sqrt t, k, e, ?_, p, ?_⟩
  · intro i
    rw [e,Ne,Complex.ofReal_inj]
    exact ((big i).1.trans_le (q i)).ne'
  · intro i
    rw [abs_of_nonneg (sub_nonneg.mpr (q i))]
    change k i - Real.sqrt t ≤ d
    apply sub_le_iff_le_add.mpr
    apply le_of_sq_le_sq _ (by positivity)
    have r := (div_le_iff₀ hd).mp (big i).2
    nlinarith [u i, Real.sq_sqrt ht.le, mul_nonneg (Real.sqrt_nonneg t) hd.le]

end Toda.DeepDet
