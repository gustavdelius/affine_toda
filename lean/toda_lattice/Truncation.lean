import ContinuumMode

open Real Filter Topology Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

theorem truncation_limit (u v : ℕ → ℝ) (b : ℕ → ℕ → ℝ) (d : ℕ → ℝ) {D K : ℝ}
    (hd : Tendsto d atTop (𝓝 D)) (hp : 0 < D)
    (h : ∀ m, Tendsto (fun n => b n m) atTop (𝓝 (v m)))
    (ht : ∀ m, ∀ᶠ n in atTop, d n * dist (u n) (b n m) ≤ K / ((m:ℝ)+1)) :
    Tendsto u atTop (𝓝 (limUnder atTop v)) ∧
      Tendsto v atTop (𝓝 (limUnder atTop v)) := by
  have he (ε : ℝ) (hε : 0 < ε) :
      ∀ᶠ m in atTop, ∀ᶠ n in atTop, dist (u n) (b n m) < ε := by
    have hs : Tendsto (fun m : ℕ => K / ((m:ℝ)+1)) atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop (tendsto_atTop_mono (f := fun m : ℕ => (m:ℝ))
        (fun _ => le_add_of_nonneg_right zero_le_one) tendsto_natCast_atTop_atTop)
    filter_upwards [hs.eventually (gt_mem_nhds (mul_pos (half_pos hp) hε))] with m hm
    filter_upwards [ht m, hd.eventually (lt_mem_nhds (half_lt_self hp))] with n hn hn'
    exact lt_of_mul_lt_mul_left
      (lt_of_le_of_lt (mul_le_mul_of_nonneg_right hn'.le dist_nonneg) (hn.trans_lt hm))
      (half_pos hp).le
  have hu : CauchySeq u := by
    apply Metric.cauchySeq_iff.mpr
    intro ε hε
    have h4 : 0 < ε/4 := by positivity
    obtain ⟨m,hm⟩ := (he _ h4).exists
    obtain ⟨N,hN⟩ := eventually_atTop.1 (hm.and (Metric.tendsto_nhds.mp (h m) _ h4))
    have aux (j) (hj : N ≤ j) : dist (u j) (v m) < ε/2 := by
      refine (dist_triangle _ (b j m) _).trans_lt ?_
      linarith [(hN j hj).1,(hN j hj).2]
    refine ⟨N, fun i hi j hj => ?_⟩
    exact (dist_triangle_right _ _ (v m)).trans_lt (by linarith [aux i hi, aux j hj])
  obtain ⟨y,hy⟩ := cauchySeq_tendsto_of_complete hu
  have hv : Tendsto v atTop (𝓝 y) := by
    apply Metric.tendsto_nhds.mpr
    intro ε hε
    filter_upwards [he _ (half_pos hε)] with m hm
    rw [dist_comm]
    exact lt_of_le_of_lt (le_of_tendsto (hy.dist (h m)) (hm.mono fun _ hi => hi.le))
      (half_lt_self hε)
  rw [hv.limUnder_eq]
  exact ⟨hy,hv⟩

variable {T W : ℕ} {a P : ℝ}

def approx (x y : Site T W) (n : ℕ) :=
  kernel 0 x.2 y.2 / ((T:ℝ)+1) + 2 * part x y n

theorem truncation_error (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P)
    (x y : Site T W) {m : ℕ} (hm : m < T/2) :
    periodicDist a x y * dist (green T W x y) (approx x y m) ≤ 4*P / ((m:ℝ)+1) := by
  have h (n : ℕ) (h1 : m < n) (h2 : n ≤ (T+1)/2) :
      periodicDist a x y * |part x y n - part x y m| ≤ 2*P / ((m:ℝ)+1) := by
    have h' := metric_tail ha x y (by omega : 0 < m+1) (by omega : m+1 < n+1) (by omega)
    rw [Nat.cast_succ, ht] at h'
    unfold part
    rw [← sum_Ico_consecutive _ (by omega : 1 ≤ m+1) (by omega : m+1 ≤ n+1),
      add_sub_cancel_left]
    exact h'
  rw [Real.dist_eq, folded, approx, show ∀ a b c d : ℝ, a+b+c-(a+2*d) = (b-d)+(c-d)
      from fun _ _ _ _ => by ring]
  refine (mul_le_mul_of_nonneg_left (abs_add_le _ _) (show 0 ≤ periodicDist a x y from dist_nonneg)).trans ?_
  rw [mul_add]
  refine (add_le_add (h (T/2) hm (by omega)) (h ((T+1)/2) (by omega) le_rfl)).trans_eq ?_
  ring

end Toda.Cylinder.Mode
