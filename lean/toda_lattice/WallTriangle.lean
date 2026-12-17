import SignedBound

open Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

def ratio (r b d e : ℝ) := max 1 (min r (√(b*d))/e)

variable {r b d e f g u v : ℝ}

theorem active_ratio (he : 0 < e) (hu : 1 < u) (h : u ≤ ratio r b d e) :
    u*e ≤ r ∧ u*e ≤ √(b*d) := by
  have hh := (le_max_iff.mp h).resolve_left (not_le.mpr hu)
  exact le_min_iff.mp ((le_div_iff₀ he).mp hh)

theorem active_wall (hb : 0 < b) (hd : 0 < d) (he : 0 < e)
    (h : d ≤ b+e) (hu : 1 < u) (hh : u*e ≤ √(b*d)) : d ≤ 4*b := by
  have hs : √(b*d) ≤ (b+d)/2 := sqrt_le_iff.mpr ⟨by positivity,by nlinarith [sq_nonneg (b-d)]⟩
  nlinarith

theorem ratio_triangle (hb : 0 < b) (hd : 0 < d) (hf : 0 < f) (he : 0 < e)
    (hg : 0 < g) (hv : 0 < v) (h1 : d ≤ b+e) (h2 : d ≤ f+g) (h3 : v ≤ e+g) :
    min (ratio r b d e) (ratio r d f g) ≤ 4 * ratio r b f v := by
  let t := min (ratio r b d e) (ratio r d f g)
  by_cases hh : t ≤ 1
  · exact hh.trans (by unfold ratio; linarith [le_max_left (1:ℝ) (min r (√(b*f))/v)])
  have ht := lt_of_not_ge hh
  obtain ⟨he1,he2⟩ := active_ratio he ht (min_le_left _ _)
  obtain ⟨hg1,hg2⟩ := active_ratio hg ht (min_le_right _ _)
  have ha := active_wall hb hd he h1 ht he2
  have hc := active_wall hf hd hg h2 ht (by rwa [mul_comm f])
  have h4 : √(b*d) ≤ 2 * √(b*f) := by
    apply sqrt_le_iff.mpr
    refine ⟨by positivity,?_⟩
    rw [mul_pow,sq_sqrt (by positivity)]
    nlinarith [mul_le_mul_of_nonneg_left hc hb.le]
  have h5 : √(d*f) ≤ 2 * √(b*f) := by
    apply sqrt_le_iff.mpr
    refine ⟨by positivity,?_⟩
    rw [mul_pow,sq_sqrt (by positivity)]
    nlinarith [mul_le_mul_of_nonneg_right ha hf.le]
  have h6 := mul_le_mul_of_nonneg_left h3 (show 0 ≤ t by linarith)
  refine le_trans ?_ (mul_le_mul_of_nonneg_left (le_max_right (1:ℝ) (min r (√(b*f))/v))
    (by norm_num : (0:ℝ) ≤ 4))
  rw [← mul_div_assoc, le_div_iff₀ hv, mul_min_of_nonneg _ _ (by norm_num : (0:ℝ) ≤ 4)]
  change t*v ≤ _
  change t*e ≤ r at he1
  change t*g ≤ r at hg1
  change t*e ≤ _ at he2
  change t*g ≤ _ at hg2
  apply le_min <;> nlinarith

end Toda.Cluster
