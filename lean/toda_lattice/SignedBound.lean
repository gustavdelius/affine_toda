import SignedStep

open Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {I : Type} [DecidableEq I] {s : Finset I} {a w : I → I → ℝ}
    {t K c M : ℝ} {z : I → ℝ}

/-- Charge a pair to one of its endpoints. The signed coefficients are
only constrained by their sums on subsets, including the diagonal. -/
theorem signed_bound (n : ℕ) (hn : s.card ≤ n) (ht : 0 ≤ t) (hk : 0 ≤ K)
    (hc : 0 ≤ c) (hM : 0 ≤ M) (h : Similarity s w c M) (hb : Budget s a t)
    (ha : ∀ k ∈ s, ∀ l ∈ s, |a k l| ≤ K) (hz : ∀ i ∈ s, 0 ≤ z i)
    (he : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → w i j ≤ max (z i) (z j)) :
    energy s a w M ≤ t * ∑ i ∈ s, z i + loss n K t c := by
  induction n generalizing s a K M with
  | zero =>
    have hs := card_eq_zero.mp (by omega : s.card = 0)
    simp [hs,energy,rect,loss]
  | succ n ih =>
    by_cases hh : s.card ≤ 1
    · exact (singleton_energy hb hh hM w).trans (add_nonneg
        (mul_nonneg ht (sum_nonneg hz)) (loss_nonneg _ hk ht hc))
    obtain ⟨i,hi,j,hj,hij,hzj,hw⟩ := max_pair h (by omega) he
    have hp := h.pos i hi j hj hij
    have hu := h.cap i hi j hj hij
    have hsub : s.erase j ⊆ s := erase_subset _ _
    have hsmall : Similarity (s.erase j) w c (w i j) :=
      ⟨h.sym,fun k hk l hl => h.pos k (hsub hk) l (hsub hl),
       fun k hk l hl => hw.cap k (hsub hk) l (hsub hl),
       fun k hk l hl u hu => h.tri k (hsub hk) l (hsub hl) u (hsub hu)⟩
    have hb' := budget_contract (j := j) (s := s.erase j) (a := a) (t := t)
      (by rwa [insert_erase hj]) (notMem_erase _ _) i
    have ha' := contract_abs (a := a) (s := s.erase j) (j := j) ht
      (by rwa [insert_erase hj]) i
    have hi' := ih (by rw [card_erase_of_mem hj]; omega) (by positivity) hp hsmall hb' ha'
      (fun k h => hz k (hsub h)) (fun k hk l hl => he k (hsub hk) l (hsub hl))
    have hl : (s.card:ℝ)^2 * K * c ≤ ((n:ℝ)+1)^2 * K * c :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
        (pow_le_pow_left₀ (by positivity) (by exact_mod_cast hn) 2) hk) hc
    refine (energy_anti hb w hu).trans ((merge_step hw hi hj hij rfl hc ha t).trans ?_)
    rw [← sum_erase_add _ z hj,loss]
    linarith [mul_le_mul_of_nonneg_left hzj ht]

theorem signed_pairs (n : ℕ) (hn : s.card ≤ n) (ht : 0 ≤ t) (hk : 0 ≤ K)
    (hc : 0 ≤ c) (hM : 0 ≤ M) (h : Similarity s w c M) (hb : Budget s a t)
    (ha : ∀ k ∈ s, ∀ l ∈ s, |a k l| ≤ K) (hz : ∀ i ∈ s, 0 ≤ z i)
    (he : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → w i j ≤ max (z i) (z j))
    (hd : ∀ i ∈ s, a i i = 0) :
    (∑ i ∈ s, ∑ j ∈ s.erase i, a i j * w i j) ≤ t * ∑ i ∈ s, z i + loss n K t c := by
  refine le_trans (le_of_eq ?_) (signed_bound n hn ht hk hc hM h hb ha hz he)
  apply sum_congr rfl
  intro i hi
  rw [← sum_erase_add s (fun j => a i j * padded w M i j) hi,hd i hi,zero_mul,add_zero]
  apply sum_congr rfl
  intro j hj
  rw [padded,ite_eq_right (mem_erase.mp hj).1.symm]

end Toda.Cluster
