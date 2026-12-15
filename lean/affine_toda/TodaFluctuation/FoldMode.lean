module

public import TodaFluctuation.FoldDecay

/-! In the cyclic realization αⱼ = eⱼ − eⱼ₊₁, summing a wave against
simple roots takes its backward difference. The resonance has a nonzero
limit in the invariant combination of channels n − a and −(n − a). -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Toda.Classical (wave phase_ne self_conjugate)
open ZMod AddChar Filter Topology MeasureTheory

variable {n : ℕ} [NeZero (2*n)]

def C (a : ℕ) (ξ : ℂ) (j : ZMod (2*n)) :=
  (wave (a:ZMod (2*n)) j + wave (-(a:ZMod (2*n))) j) * Complex.exp ξ
def D (n a : ℕ) (ξ : ℂ) := (Real.cos (theta n a):ℂ)^2 * Complex.exp ξ ^ 2

def Regular (n a : ℕ) [NeZero (2*n)] (ξ : ℂ) (μ : ℝ) :=
  ∀ (j : ZMod (2*n)) (x : ℝ), tau (C a ξ j) (D n a ξ) μ x ≠ 0

def modeHead (a : ℕ) (ξ : ℂ) (μ : ℝ) (j : ZMod (2*n)) (x : ℝ) :=
  wave n j * head (C a ξ j) (D n a ξ) μ x -
    wave n (j-1) * head (C a ξ (j-1)) (D n a ξ) μ x

def modeTangent (a : ℕ) (ξ : ℂ) (μ : ℝ) (j : ZMod (2*n)) (x : ℝ) :=
  wave n j * tangent (C a ξ j) (D n a ξ) μ x -
    wave n (j-1) * tangent (C a ξ (j-1)) (D n a ξ) μ x

def modeTail (a : ℕ) (ξ : ℂ) (μ : ℝ) (j : ZMod (2*n)) :=
  wave n j * tail (C a ξ j) (D n a ξ) μ -
    wave n (j-1) * tail (C a ξ (j-1)) (D n a ξ) μ

def symmetricWave (k j : ZMod (2*n)) := wave k j + wave (-k) j
def channel (k j : ZMod (2*n)) := symmetricWave k j - symmetricWave k (j-1)

variable {a : ℕ} {μ : ℝ} {ξ : ℂ}

omit [NeZero (2*n)] in
theorem D_ne (ha : 0 < a) (h : a < n) (ξ : ℂ) : D n a ξ ≠ 0 := by
  obtain ⟨hp,hq⟩ := bounds ha h
  have hc := Real.cos_pos_of_mem_Ioo (show theta n a ∈ Set.Ioo (-(Real.pi/2)) (Real.pi/2)
    from ⟨by linarith, hq⟩)
  exact mul_ne_zero (pow_ne_zero 2 (Complex.ofReal_ne_zero.mpr hc.ne'))
    (pow_ne_zero 2 (Complex.exp_ne_zero _))

omit [NeZero (2*n)] in
theorem nat_ne {k : ℕ} (hk : 0 < k) (h : k ≤ n) : (k : ZMod (2*n)) ≠ 0 := by
  rw [← ZMod.val_pos, ZMod.val_natCast_of_lt (by omega)]
  exact hk

theorem neg_last : -(n:ZMod (2*n)) = n := by
  have hn := NeZero.pos (2*n)
  exact (self_conjugate (nat_ne (by omega) le_rfl)).mpr
    (by rw [ZMod.val_natCast_of_lt (by omega)])

theorem channel_ne {k : ZMod (2*n)} (hk : k ≠ 0) : channel k 1 ≠ 0 := by
  have h : stdAddChar k ≠ 1 := by
    rw [← (stdAddChar (N := 2*n)).map_zero_eq_one]
    exact injective_stdAddChar.ne hk
  simp only [channel, symmetricWave, sub_self, wave, mul_one, mul_zero, map_zero_eq_one,
    map_neg_eq_inv]
  intro e
  have u : (stdAddChar k - 1)^2 = 0 := by
    rw [← mul_zero (stdAddChar k), ← e]
    field_simp [phase_ne]
    ring
  exact h (sub_eq_zero.mp (sq_eq_zero_iff.mp u))

theorem modeTail_channel (h : a < n) (ξ : ℂ) (μ : ℝ) (j : ZMod (2*n)) :
    modeTail a ξ μ j = tail (Complex.exp ξ) (D n a ξ) μ * channel (↑(n-a)) j := by
  have e : (↑(n-a) : ZMod (2*n)) = ↑n - ↑a := Nat.cast_sub h.le
  have u (i : ZMod (2*n)) :
      wave n i * C a ξ i = symmetricWave (↑(n-a)) i * Complex.exp ξ := by
    rw [symmetricWave, e, sub_eq_add_neg, neg_add, neg_last, neg_neg]
    simp only [C, wave, add_mul, map_add_eq_mul]
    ring
  have v (i : ZMod (2*n)) :
      wave n i * tail (C a ξ i) (D n a ξ) μ =
        tail (Complex.exp ξ) (D n a ξ) μ * symmetricWave (↑(n-a)) i := by
    unfold tail
    rw [← mul_assoc, ← mul_assoc, ← mul_div_assoc (wave n i), u]
    ring
  rw [modeTail, v, v, channel, mul_sub]

theorem modeTail_ne (ha : 0 < a) (h : a < n) (hm : 0 < μ) (ξ : ℂ) :
    modeTail a ξ μ (1 : ZMod (2*n)) ≠ 0 := by
  rw [modeTail_channel h]
  have m : 2*(μ:ℂ) ≠ 0 := mul_ne_zero two_ne_zero (Complex.ofReal_ne_zero.mpr hm.ne')
  exact mul_ne_zero (mul_ne_zero (mul_ne_zero (div_ne_zero (Complex.exp_ne_zero _) m)
    (div_ne_zero one_ne_zero (D_ne ha h ξ))) (neg_ne_zero.mpr (inv_ne_zero m)))
    (channel_ne (nat_ne (by omega) (Nat.sub_le _ _)))

theorem modeHead_left (hm : 0 < μ) (a : ℕ) (ξ : ℂ) (j : ZMod (2*n)) :
    Tendsto (modeHead a ξ μ j) atBot (𝓝 0) := by
  have e (i : ZMod (2*n)) := (head_left hm (C a ξ i) (D n a ξ)).const_mul (wave n i)
  simpa only [mul_zero, sub_zero] using! (e j).sub (e (j-1))

theorem modeHead_right (hm : 0 < μ) (hd : D n a ξ ≠ 0) (j : ZMod (2*n)) :
    Tendsto (modeHead a ξ μ j) atTop (𝓝 0) := by
  have e (i : ZMod (2*n)) := (head_right hm (C a ξ i) hd).const_mul (wave n i)
  simpa only [mul_zero, sub_zero] using! (e j).sub (e (j-1))

theorem modeTangent_left (hm : 0 < μ) (a : ℕ) (ξ : ℂ) (j : ZMod (2*n)) :
    Tendsto (modeTangent a ξ μ j) atBot (𝓝 0) := by
  have e (i : ZMod (2*n)) := (tangent_left hm (C a ξ i) (D n a ξ)).const_mul (wave n i)
  simpa only [mul_zero, sub_zero] using! (e j).sub (e (j-1))

theorem modeTangent_right (hm : 0 < μ) (hd : D n a ξ ≠ 0) (j : ZMod (2*n)) :
    Tendsto (modeTangent a ξ μ j) atTop (𝓝 (modeTail a ξ μ j)) := by
  have e (i : ZMod (2*n)) := (tangent_right hm (C a ξ i) hd).const_mul (wave n i)
  exact (e j).sub (e (j-1))

theorem nonzero_limit {f : ℝ → ℂ} {r : ℂ} (hr : Tendsto f atTop (𝓝 r)) (nr : r ≠ 0) :
    ¬ MemLp f 2 volume := by
  intro h
  have pos : 0 < ‖r‖ / 2 := half_pos (norm_pos_iff.mpr nr)
  obtain ⟨A,hA⟩ := eventually_atTop.mp (hr.norm.eventually
    (lt_mem_nhds (show ‖r‖ / 2 < ‖r‖ from half_lt_self (norm_pos_iff.mpr nr))))
  let ν := volume.restrict (Set.Ioi A)
  have ll : MemLp f 2 ν := h.restrict _
  have cc : MemLp (fun _ : ℝ => ‖r‖ / 2) 2 ν := by
    apply ll.of_le aestronglyMeasurable_const
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    rw [Real.norm_of_nonneg pos.le]
    exact (hA x (le_of_lt hx)).le
  have lt := ((memLp_const_iff (by norm_num) (by norm_num)).mp cc).resolve_left pos.ne'
  simp [ν, Measure.restrict_apply, Real.volume_Ioi] at lt

theorem modeTangent_not_L2 (ha : 0 < a) (h : a < n) (hm : 0 < μ) (ξ : ℂ) :
    ¬ Domain.L2 (modeTangent (n := n) a ξ μ) :=
  fun hl => nonzero_limit (modeTangent_right hm (D_ne ha h ξ) 1)
    (modeTail_ne ha h hm ξ) (hl 1)

end Toda.Folded
