import DiagonalMode

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ}

theorem diagonal_part (x : Site T W) (n : ℕ) :
    part x x n = ∑ k ∈ Ico 1 (n+1), amplitude x x k := by
  simp [part, amplitude, term, wave]

theorem diagonal_nonneg (x : Site T W) (n : ℕ) : 0 ≤ part x x n := by
  rw [diagonal_part]
  exact sum_nonneg (fun _ _ => div_nonneg (kernel_nonneg (sq_nonneg _) _ _) (by positivity))

theorem harmonic_band {q n : ℕ} (h : q < n) :
    log (((n:ℝ)+1)/(q+1)) - 1 ≤ ∑ k ∈ Ico (q+1) (n+1), (k:ℝ)⁻¹ := by
  have h1 := log_add_one_le_harmonic n
  have h2 := harmonic_le_one_add_log q
  have he (k : ℕ) : Icc 1 k = Ico 1 (k+1) := by ext; simp
  simp only [harmonic_eq_sum_Icc, Rat.cast_sum, Rat.cast_inv, Rat.cast_natCast, he,
    Nat.cast_succ] at h1 h2
  rw [← sum_Ico_consecutive _ (by omega : 1 ≤ q+1) (by omega : q+1 ≤ n+1)] at h1
  have hl : log q ≤ log ((q:ℝ)+1) := by
    by_cases hz : q = 0
    · simp [hz]
    exact log_le_log (by positivity) (by linarith)
  rw [log_div (by positivity) (by positivity)]
  linarith

theorem diagonal_band (x : Site T W) {q n : ℕ} (h : q < n) (hn : n ≤ (T+1)/2)
    (hq : ((T:ℝ)+1) ≤ clearance x.2 * (q+1)) :
    (log (((n:ℝ)+1)/(q+1)) - 1) / (4*π) ≤ part x x n + 2 := by
  let d := clearance x.2
  let N := (T:ℝ)+1
  let f := fun k : ℕ => -(1/(k:ℝ))
  have hd : 0 < d := lt_of_lt_of_le one_pos (clearance_ge _)
  have hp : 0 < N := by unfold N; positivity
  have hh : d * ∑ k ∈ Ico (q+1) (n+1),
      ((k:ℝ)⁻¹/(4*π) - 1/N - amplitude x x k) ≤ d := by
    rw [mul_sum]
    calc
      _ ≤ ∑ k ∈ Ico (q+1) (n+1), N * (f (k+1) - f k) := by
        apply sum_le_sum
        intro k hk
        obtain ⟨hl,hu⟩ := mem_Ico.mp hk
        simpa only [f,N,d,Nat.cast_succ,neg_sub_neg] using
          diagonal_error x (by omega : 0 < k) (by omega : k ≤ (T+1)/2)
      _ ≤ d := by
        rw [← mul_sum, sum_Ico_sub _ (by omega : q+1 ≤ n+1)]
        unfold f
        rw [neg_sub_neg, Nat.cast_succ, mul_sub, mul_one_div]
        exact (sub_le_self _ (by positivity)).trans ((div_le_iff₀ (by positivity)).mpr hq)
  have ha := le_of_mul_le_mul_left (hh.trans_eq (mul_one d).symm) hd
  rw [sum_sub_distrib, sum_sub_distrib, ← sum_div, sum_const, Nat.card_Ico, nsmul_eq_mul,
    ← mul_div_assoc, mul_one] at ha
  have hle : ((n+1-(q+1):ℕ):ℝ)/N ≤ 1 := (div_le_one hp).mpr (by
    unfold N; exact_mod_cast (show n+1-(q+1) ≤ T+1 by omega))
  have h0 := diagonal_nonneg x q
  rw [diagonal_part] at h0
  rw [diagonal_part, ← sum_Ico_consecutive _ (by omega : 1 ≤ q+1) (by omega : q+1 ≤ n+1)]
  linarith [div_le_div_of_nonneg_right (harmonic_band h) (by positivity : 0 ≤ 4*π)]

theorem diagonal_log (x : Site T W) {n : ℕ} (hn : n ≤ (T+1)/2)
    {d : ℝ} (hd' : 0 < d) (hc : d ≤ clearance x.2) (hd : d ≤ (T:ℝ)+1) :
    (log ((((n:ℝ)+1)*d)/(2*((T:ℝ)+1))) - 1)/(4*π) ≤ part x x n + 2 := by
  let N := (T:ℝ)+1
  let q := ⌊N/d⌋₊
  have hp : 0 < N := by unfold N; positivity
  have hq : N ≤ d*((q:ℝ)+1) := by
    rw [mul_comm]
    exact ((div_lt_iff₀ hd').mp (Nat.lt_floor_add_one (N/d))).le
  have h2 : d*((q:ℝ)+1) ≤ 2*N := by
    have hh : (q:ℝ)*d ≤ N := (le_div_iff₀ hd').mp (Nat.floor_le (by positivity))
    change d ≤ N at hd
    linarith
  have hh : (((n:ℝ)+1)*d)/(2*N) ≤ ((n:ℝ)+1)/(q+1) := by
    rw [div_le_div_iff₀ (by positivity) (by positivity), mul_assoc]
    exact mul_le_mul_of_nonneg_left h2 (by positivity)
  refine (div_le_div_of_nonneg_right (sub_le_sub (log_le_log (by positivity) hh) (le_refl (1:ℝ))) (by positivity : 0 ≤ 4*π)).trans ?_
  by_cases h : q < n
  · exact diagonal_band x h hn (hq.trans (mul_le_mul_of_nonneg_right hc (by positivity)))
  have hl : log (((n:ℝ)+1)/(q+1)) ≤ 0 := log_nonpos (by positivity)
    ((div_le_one (by positivity)).mpr (by exact_mod_cast (show n+1 ≤ q+1 by omega)))
  exact le_trans (div_nonpos_of_nonpos_of_nonneg (by linarith) (by positivity))
    (by linarith [diagonal_nonneg x n])

end Toda.Cylinder.Mode
