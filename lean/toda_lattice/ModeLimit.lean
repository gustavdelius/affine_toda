import Truncation

open Real Filter Topology Finset Toda.NN Toda.NN.Grid
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

def fourierTerm (L : ℝ) {P : ℝ} (x y : Point P) (k : ℕ) : ℝ :=
  let w := freq P k
  cos (w * dist x.1 y.1) * spatial L P w w x.2 y.2

def fourierPartial (L : ℝ) {P : ℝ} (x y : Point P) (m : ℕ) : ℝ :=
  min x.2 y.2 * (L - max x.2 y.2) / (L * P) +
    2 * ∑ k ∈ Ico 1 (m+1), fourierTerm L x y k

/-- Fourier series of the continuum Dirichlet cylinder, summed in
symmetric order. Only values away from coincidence are used. -/
def continuumGreen (L : ℝ) {P : ℝ} (x y : Point P) :=
  limUnder atTop (fourierPartial L x y)

theorem zero_scaled {T W : ℕ} {a P L : ℝ} (ha : 0 < a)
    (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L) (u v : Site T W) :
    kernel 0 u.2 v.2 / ((T:ℝ)+1) =
    min (center P a u).2 (center P a v).2 * (L - max (center P a u).2 (center P a v).2) /
      (L * P) := by
  have he (z : Site T W) : (center P a z).2 = coord z.2 * a := rfl
  rw [zero_mode, he, he, ← min_mul_of_nonneg _ _ ha.le, ← max_mul_of_nonneg _ _ ha.le,
    ← ht, ← hw, width, ← sub_mul]
  field_simp

variable {T W : ℕ → ℕ} {a : ℕ → ℝ} {P L : ℝ} {x y : Point P}
    (ha : ∀ n, 0 < a n) (ht : ∀ n, ((T n:ℝ)+1)*a n = P)
    (hw : ∀ n, ((W n:ℝ)+2)*a n = L) (hz : Tendsto a atTop (𝓝 0))
    (u v : (n : ℕ) → Site (T n) (W n))
    (hx : Tendsto (fun n => center P (a n) (u n)) atTop (𝓝 x))
    (hy : Tendsto (fun n => center P (a n) (v n)) atTop (𝓝 y))

include ha ht hz in
theorem eventually_modes (m : ℕ) : ∀ᶠ n in atTop, m < T n / 2 := by
  have hp : 0 < P := by rw [← ht 0]; have := ha 0; positivity
  have hh : Tendsto (fun n => ((m:ℝ)*2+2)*a n) atTop (𝓝 0) := by
    simpa using hz.const_mul ((m:ℝ)*2+2)
  filter_upwards [hh.eventually (gt_mem_nhds hp)] with n hn
  rw [← ht n] at hn
  have h : m*2+2 < T n + 1 := by
    exact_mod_cast (lt_of_mul_lt_mul_right hn (ha n).le)
  omega

include ha ht hw hz hx hy in
theorem term_limit {k : ℕ} (hk : 0 < k) :
    Tendsto (fun n => term k (v n) (u n) / ((T n:ℝ)+1)) atTop
      (𝓝 (fourierTerm L x y k)) := by
  have hp : 0 < P := by rw [← ht 0]; have := ha 0; positivity
  have hl : 0 < L := by rw [← hw 0]; have := ha 0; positivity
  let w := freq P k
  have hpos : 0 < w := by unfold w freq; positivity
  have h0 : Tendsto a atTop (𝓝[>] 0) :=
    tendsto_nhdsWithin_iff.mpr ⟨hz, Eventually.of_forall ha⟩
  have hd := (dispersion_limits w).1.comp h0
  have hc := (dispersion_limits w).2.comp h0
  have hcos := continuous_cos.continuousAt.tendsto.comp ((hx.fst_nhds.dist hy.fst_nhds).const_mul w)
  have h1 := continuous_sinh.continuousAt.tendsto.comp (hd.mul (hx.snd_nhds.min hy.snd_nhds))
  have h2 := continuous_sinh.continuousAt.tendsto.comp
    (hd.mul (tendsto_const_nhds (x := L) |>.sub (hx.snd_nhds.max hy.snd_nhds)))
  have h3 := continuous_sinh.continuousAt.tendsto.comp (hd.mul_const L)
  have hne : w * sinh (w * L) ≠ 0 := (mul_pos hpos (sinh_pos_iff.mpr (mul_pos hpos hl))).ne'
  apply (hcos.mul (((h1.mul h2).div (hc.mul h3) hne).div_const P)).congr'
  filter_upwards [eventually_modes ha ht hz k] with n hn
  rw [term, wave_scaled (ha n) (ht n), mul_div_assoc, ← amplitude,
    amplitude_scaled (ha n) (ht n) (hw n) _ _ hk (by omega)]
  rfl

include ha ht hw hz hx hy in
theorem partial_limit (m : ℕ) :
    Tendsto (fun n => approx (u n) (v n) m) atTop (𝓝 (fourierPartial L x y m)) := by
  have h1 := ((hx.snd_nhds.min hy.snd_nhds).mul
    ((tendsto_const_nhds (x := L)).sub (hx.snd_nhds.max hy.snd_nhds))).div_const (L * P)
  have h2 := tendsto_finsetSum (Ico 1 (m+1)) (fun k hk =>
    term_limit ha ht hw hz u v hx hy (show 0 < k from (mem_Ico.mp hk).1))
  apply (h1.add (h2.const_mul 2)).congr'
  filter_upwards with n
  rw [approx, zero_scaled (ha n) (ht n) (hw n)]
  rfl

end Toda.Cylinder.Mode
