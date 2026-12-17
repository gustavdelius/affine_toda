import SignedMerge

open Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {I : Type} [DecidableEq I] {s : Finset I} {i j : I} {a w : I → I → ℝ}
    {t K c M : ℝ} {z : I → ℝ}

theorem merge_step (h : Similarity s w c M) (hi : i ∈ s) (hj : j ∈ s)
    (hne : i ≠ j) (he : w i j = M) (hc : 0 ≤ c)
    (ha : ∀ k ∈ s, ∀ l ∈ s, |a k l| ≤ K) (t : ℝ) :
    energy s a w M ≤ energy (s.erase j) (contract a i j t) w M + t*M +
      (s.card:ℝ)^2 * K * c := by
  rw [energy_contract a w t M (mem_erase.mpr ⟨hne,hi⟩) (notMem_erase j s),insert_erase hj]
  have hsum : rect s (fun _ _ => K*c) = (s.card:ℝ)^2*K*c := by
    simp only [rect,sum_const,nsmul_eq_mul]
    ring
  rw [← hsum, ← rect_add]
  apply sum_le_sum
  intro k hk
  apply sum_le_sum
  intro l hl
  have hh := mul_le_mul (ha k hk l hl) (redirect_error h hi hj hne he hc k hk l hl)
    (abs_nonneg _) ((abs_nonneg _).trans (ha k hk l hl))
  rw [← abs_mul,mul_sub] at hh
  exact sub_le_iff_le_add'.mp (abs_le.mp hh).2

omit [DecidableEq I] in
theorem max_pair (h : Similarity s w c M) (hn : 1 < s.card)
    (hz : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → w i j ≤ max (z i) (z j)) :
    ∃ i ∈ s, ∃ j ∈ s, i ≠ j ∧ w i j ≤ z j ∧ Similarity s w c (w i j) := by
  obtain ⟨a,ha,b,hb,hab⟩ := one_lt_card.mp hn
  obtain ⟨⟨i,j⟩,hp,he⟩ := exists_max_image s.offDiag (fun p => w p.1 p.2)
    ⟨(a,b),mem_offDiag.mpr ⟨ha,hb,hab⟩⟩
  obtain ⟨hi,hj,hij⟩ := mem_offDiag.mp hp
  have hh : Similarity s w c (w i j) :=
    ⟨h.sym,h.pos,fun k hk l hl hkl => he (k,l) (mem_offDiag.mpr ⟨hk,hl,hkl⟩), h.tri⟩
  rcases le_max_iff.mp (hz i hi j hj hij) with h1|h1
  · exact ⟨j,hj,i,hi,Ne.symm hij,by rw [h.sym j i]; exact h1,by rw [h.sym j i]; exact hh⟩
  exact ⟨i,hi,j,hj,hij,h1,hh⟩

def loss : ℕ → ℝ → ℝ → ℝ → ℝ
  | 0, _, _, _ => 0
  | n+1, K, t, c => loss n (4*K+t) t c + ((n:ℝ)+1)^2 * K * c

theorem loss_nonneg (n : ℕ) (hk : 0 ≤ K) (ht : 0 ≤ t) (hc : 0 ≤ c) : 0 ≤ loss n K t c := by
  induction n generalizing K with
  | zero => exact le_rfl
  | succ n ih => exact add_nonneg (ih (by positivity)) (by positivity)

theorem singleton_energy (h : Budget s a t) (hn : s.card ≤ 1)
    (hM : 0 ≤ M) (w : I → I → ℝ) : energy s a w M ≤ 0 := by
  apply sum_nonpos
  intro k hk
  apply sum_nonpos
  intro l hl
  rw [card_le_one.mp hn l hl k hk]
  have hh := h {k} (singleton_subset_iff.mpr hk) (singleton_nonempty _)
  simp [rect] at hh
  exact mul_nonpos_of_nonpos_of_nonneg hh (by simpa [padded] using hM)

end Toda.Cluster
