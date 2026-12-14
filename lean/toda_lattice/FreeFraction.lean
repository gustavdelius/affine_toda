import WickBlocks
import DiscRescale
open Filter Topology MeasureTheory Toda.NN Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {R : Type} [Fintype R] [DecidableEq R]

theorem free_share_norm (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :
    ‖reference m R‖ ^ (m.T+1) = freeShare m R := by
  let G := (freeHalf _).pair (rowLaw m.W R)
  have he (p) : G.v p = G.u p := by
    have h : (freeHalf (Site 0 m.W × R)).bar = freeHalf _ := by
      simp [Factor.bar,freeHalf]
    change (freeHalf _).bar.wave _ _ = (freeHalf _).wave _ _
    rw [h]
  have hr : (spectralRadius ℂ (freeRow m R)).toReal = ‖freeRow m R‖ := by
    change (spectralRadius ℂ G.op).toReal = ‖G.op‖
    rw [(G.gram_adjoint he).spectralRadius_eq_nnNorm]
    rfl
  have hf : 0 < 1 / freeTrace m R := one_div_pos.mpr (freeTrace_spec m R).1
  rw [reference,norm_smul,Complex.norm_real,Real.norm_eq_abs,freeScale,
    abs_of_pos (Real.rpow_pos_of_pos hf _),mul_pow,Real.rpow_inv_natCast_pow hf.le
      (Nat.succ_ne_zero _),freeShare,hr,one_div,inv_mul_eq_div]

end Toda.OS
namespace Toda.Transfer

theorem slow_ticks {N : ℕ → ℕ} (hp : ∀ i, 0 < N i)
    (hl : Tendsto (fun i => 1/(N i:ℝ)) atTop (𝓝 0)) :
    ∃ k : ℕ → ℕ, (∀ i, 0 < k i) ∧ (∀ i, N i ≤ k i * (i+1)) ∧
      Tendsto (fun i => (k i:ℝ) * (1/(N i:ℝ))) atTop (𝓝 0) := by
  let k := fun i => ⌈(N i:ℝ) / ((i:ℝ)+1)⌉₊
  have hh (i : ℕ) : (N i:ℝ) ≤ (k i:ℝ) * ((i:ℝ)+1) :=
    (div_le_iff₀ (by positivity)).mp (Nat.le_ceil _)
  have hm (i) : N i ≤ k i * (i+1) := by exact_mod_cast hh i
  refine ⟨k,fun i => Nat.pos_of_ne_zero (fun he => ?_),hm,?_⟩
  · have h := hm i
    rw [he,zero_mul] at h
    exact (hp i).not_ge h
  · have hu := tendsto_one_div_add_atTop_nhds_zero_nat.add hl
    rw [add_zero] at hu
    apply squeeze_zero (fun _ => by positivity) _ hu
    intro i
    have hn : 0 < (N i:ℝ) := by exact_mod_cast hp i
    have h : (k i:ℝ) ≤ (N i:ℝ) / ((i:ℝ)+1) + 1 :=
      (Nat.ceil_lt_add_one (by positivity)).le
    apply (mul_le_mul_of_nonneg_right h (by positivity : 0 ≤ 1 / (N i:ℝ))).trans_eq
    field_simp

theorem positive_fraction {N : ℕ → ℕ} (hp : ∀ i, 0 < N i)
    (hl : Tendsto (fun i => 1/(N i:ℝ)) atTop (𝓝 0))
    {r : ℕ → ℝ} (hr : ∀ i, 0 ≤ r i)
    (h : ∀ f k : ℕ → ℕ, Tendsto f atTop atTop → (∀ j, 0 < k j) →
      Tendsto (fun j => (k j:ℝ) * (1/(N (f j):ℝ))) atTop (𝓝 0) →
      ∀ᶠ j in atTop, 1/2 < r (f j)^k j) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ᶠ i in atTop, δ ≤ r i ^ N i := by
  by_contra! hn
  have he (j : ℕ) : ∃ i : ℕ, j ≤ i ∧ r i ^ N i < (1/2:ℝ)^(j+1) := by
    have h' := hn ((1/2:ℝ)^(j+1)) (by positivity)
    obtain ⟨i,hi,hj⟩ := (h'.and_eventually (eventually_ge_atTop j)).exists
    exact ⟨i,hj,hi⟩
  choose f hf he' using he
  have ht : Tendsto f atTop atTop := tendsto_atTop_mono hf tendsto_id
  obtain ⟨k,hk,hm,hu⟩ := slow_ticks (N := N ∘ f) (fun i => hp _) (hl.comp ht)
  obtain ⟨j,hj⟩ := (h f k ht hk hu).exists
  have hr' : r (f j) ≤ 1 := by
    by_contra! hh
    exact (he' j).not_ge ((pow_le_one₀ (by norm_num) (by norm_num : (1/2:ℝ) ≤ 1)).trans
      (one_le_pow₀ hh.le))
  have hb := pow_le_pow_of_le_one (hr _) hr' (hm j)
  rw [pow_mul] at hb
  exact (he' j).not_ge ((pow_le_pow_left₀ (by norm_num) hj.le _).trans hb)

end Toda.Transfer
