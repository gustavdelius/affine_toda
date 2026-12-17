import ImageBound
open Filter Topology Real Toda.NN Toda.Transfer Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ}

theorem wave_limit {d c s x y : ℕ → ℝ} {w t X Y : ℝ} (hL : 0 < L) (hw : 0 < w)
    (hd : Tendsto d atTop (𝓝 w)) (hc : Tendsto c atTop (𝓝 w))
    (hs : Tendsto s atTop (𝓝 t)) (hx : Tendsto x atTop (𝓝 X)) (hy : Tendsto y atTop (𝓝 Y)) :
    Tendsto (fun i => waveImage L w (d i) (c i) (s i) (x i) (y i))
      atTop (𝓝 (waveImage L w w w t X Y)) := by
  have hu := sub_pos.mpr (exp_lt_one_iff.mpr (neg_neg_of_pos hw))
  have h1 := (hd.mul (hs.const_sub 1)).neg.rexp
  have h2 := (hd.mul (hs.const_add 1)).neg.rexp
  have hx' := (Real.continuous_sin.tendsto _).comp (hx.const_mul w)
  have hy' := (Real.continuous_sin.tendsto _).comp (hy.const_mul w)
  exact ((hx'.mul hy').div
    (hc.const_mul L) (mul_pos hL hw).ne').mul
      ((h1.add h2).div (hd.neg.rexp.const_sub 1) hu.ne')

def continuumImage (L t X Y : ℝ) (j : ℕ) :=
  let w := frequency L j
  waveImage L w w w t X Y

theorem image_sum_bound (hL : 0 < L) (m : Mesh 1 L) {s : ℝ} (hs : 0 ≤ s)
    (ht : s ≤ 1/2) (x y : ℝ) :
    ‖∑' j, latticeImage m s x y j‖ ≤ ∑' j, capImage L j := by
  have h := latticeImage_bound hL m hs ht x y
  have hf := Summable.of_norm_bounded (cap_summable hL) h
  exact (norm_tsum_le_tsum_norm hf.norm).trans (hf.norm.tsum_le_tsum h (cap_summable hL))

namespace Schedule
variable (b : Schedule L) {s x y : ℕ → ℝ} {t X Y : ℝ}

theorem single_image_limit (hs : Tendsto s atTop (𝓝 t)) (hx : Tendsto x atTop (𝓝 X))
    (hy : Tendsto y atTop (𝓝 Y)) (j : ℕ) :
    Tendsto (fun i => latticeImage ((b.rows Unit).m i) (s i) (x i) (y i) j) atTop
      (𝓝 (continuumImage L t X Y j)) := by
  have ha : Tendsto (fun i => dt (b.t i)) atTop (𝓝[>] 0) :=
    tendsto_nhdsWithin_iff.mpr ⟨(b.rows Unit).small,Eventually.of_forall fun i => dt_pos _⟩
  have hw : 0 < frequency L j := by have := b.length; unfold frequency; positivity
  refine (wave_limit b.length hw (b.mode_limit j) ((dispersion_limits _).2.comp ha)
    hs hx hy).congr' ?_
  filter_upwards [b.wide j] with i hi
  let m := (b.rows Unit).m i
  have he : j < m.W+1 := Nat.lt_succ_of_le hi
  rw [latticeImage,dite_eq_left he]
  dsimp only
  rw [rate_eq m]
  rfl

theorem image_limit (hs : Tendsto s atTop (𝓝 t)) (hx : Tendsto x atTop (𝓝 X))
    (hy : Tendsto y atTop (𝓝 Y)) (ht : ∀ᶠ i in atTop, s i ∈ Set.Icc (0:ℝ) (1/2)) :
    Tendsto (fun i => ∑' j, latticeImage ((b.rows Unit).m i) (s i) (x i) (y i) j) atTop
      (𝓝 (∑' j, continuumImage L t X Y j)) := by
  refine tendsto_tsum_of_dominated_convergence (cap_summable b.length)
    (b.single_image_limit hs hx hy) ?_
  filter_upwards [ht] with i hi
  exact latticeImage_bound b.length _ hi.1 hi.2 _ _

end Schedule
end Toda.Cylinder.Sine
