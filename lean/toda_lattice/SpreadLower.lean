import LocalLower

open Real Finset Toda.Newton
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ} {a P L r s : ℝ}

theorem averaging {I : Type} [Fintype I] (p f : I → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hm : ∑ i, p i = 1) {c : ℝ}
    (hf : ∀ i, p i ≠ 0 → c ≤ f i) : c ≤ ∑ i, p i * f i := by
  calc
    c = ∑ i, p i * c := by rw [← sum_mul,hm,one_mul]
    _ ≤ _ := by
      apply sum_le_sum
      intro i _
      by_cases hi : p i = 0
      · simp [hi]
      exact mul_le_mul_of_nonneg_left (hf i hi) (hp i)

theorem spread_lower (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) (hs : 0 ≤ s) (hr : s ≤ r) (h : periodicDist a x y ≤ r+s+a) :
    profile (wall a y) (max r a) ≤
      spread (green T W) (law a x r) (law a y s) + (lowerCost + profile L P + profile 16 1) := by
  let A := max r a
  have hA : 0 < A := ha.trans_le (le_max_right _ _)
  have h1 : r ≤ A := le_max_left _ _
  have h2 : a ≤ A := le_max_right _ _
  by_cases hb : wall a y ≤ 8*A
  · have hn : 0 ≤ spread (green T W) (law a x r) (law a y s) := by
      apply sum_nonneg
      intro i _
      exact mul_nonneg (sum_nonneg (fun j _ => mul_nonneg (exit_nonneg (network T W) _ _ _)
        (green_nonneg (network T W) _ _))) (exit_nonneg (network T W) _ _ _)
    have he : profile (wall a y) A ≤ profile 16 1 := profile_ratio (by
      rw [div_one, div_le_iff₀ hA]; linarith)
    linarith [lowerCost_nonneg,profile_nonneg L P]
  have hd : periodicDist a y x = periodicDist a x y := dist_comm _ _
  have hx : r+a < wall a x := by linarith [wall_lipschitz ha y x]
  have hy : s+a < wall a y := by linarith
  rw [← sub_le_iff_le_add, spread]
  simp_rw [mul_comm (∑ _z, _)]
  refine averaging _ _ (fun _ => exit_nonneg (network T W) _ _ _) (law_mass ha y hy) ?_
  intro w hw'
  refine averaging _ _ (fun _ => exit_nonneg (network T W) _ _ _) (law_mass ha x hx) ?_
  intro z hz
  have hz' := (exit_distance ha (hs.trans hr) x z hz).2
  have hw'' := (exit_distance ha hs y w hw').2
  have hzw : periodicDist a w z ≤
      periodicDist a y w + periodicDist a x y + periodicDist a x z := by
    unfold periodicDist
    rw [dist_comm (position a y) (position a w),dist_comm (position a x) (position a y)]
    exact (dist_triangle _ (position a x) _).trans
      (add_le_add_left (dist_triangle _ (position a y) _) _)
  have h3 : max (periodicDist a w z) a ≤ 8*A := max_le (by linarith) (by linarith)
  have h4 : wall a y / 2 ≤ wall a w := by linarith [wall_lipschitz ha y w]
  have hg := global_lower ha ht hw w z
  rw [green,green_symm (network T W)] at hg
  have he : profile (wall a y) (16*A) ≤ profile (wall a w) (max (periodicDist a w z) a) := by
    refine le_trans ?_ (profile_mono (by have := wall_pos ha y; positivity) h4
      (ha.trans_le (le_max_right _ _)) h3)
    apply profile_ratio
    field_simp
    linarith
  have hc : profile (16*A) A ≤ profile 16 1 := profile_ratio (by field_simp; norm_num)
  have ht' : profile (wall a y) A ≤ profile (wall a y) (16*A) + profile (16*A) A :=
    profile_cut (by positivity) hA
  change profile (wall a y) A - _ ≤ (laplacian T W)⁻¹ z w
  linarith

end Toda.Cylinder.Mode
