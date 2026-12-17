import LongWord
open Real Finset
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {J R : Type} [Fintype R] {α : J → Field R}

variable [DecidableEq J] {m : Multiset J}

omit [Fintype R] in
theorem AffineMarks.positive (hm : AffineMarks α m) {s : Multiset J} (hs : 2 ≤ s.card)
    (hz : total α s = 0) : ∃ c : ℝ, 0 < c ∧ ∀ j, (s.count j : ℝ) = c * m.count j := by
  obtain ⟨c,hc⟩ := hm.line s hz
  obtain ⟨j,hj⟩ := Multiset.exists_mem_of_ne_zero
    (show s ≠ 0 from fun h => by simp [h] at hs)
  have hp : 0 < (s.count j : ℝ) := by exact_mod_cast Multiset.count_pos.mpr hj
  rw [hc] at hp
  exact ⟨c,pos_of_mul_pos_left hp (by positivity),hc⟩

omit [Fintype R] in
theorem AffineMarks.minimal (hm : AffineMarks α m) {o : J} (ho : m.count o = 1)
    {s : Multiset J} (hs : 2 ≤ s.card) (hz : total α s = 0) : m.card ≤ s.card := by
  obtain ⟨c,hc,h⟩ := hm.positive hs hz
  have he := h o
  rw [ho,Nat.cast_one,mul_one] at he
  have ht : 0 < s.count o := by exact_mod_cast (he.symm ▸ hc : 0 < (s.count o : ℝ))
  have hl : 1 ≤ c := by rw [← he]; exact_mod_cast (show 1 ≤ s.count o by omega)
  apply Multiset.card_le_card
  apply Multiset.le_iff_count.mpr
  intro j
  have hj : (m.count j : ℝ) ≤ s.count j := (le_mul_of_one_le_left (by positivity) hl).trans_eq (h j).symm
  exact_mod_cast hj

omit [DecidableEq J] in
theorem uv_ratio_four {s : Multiset J} (hd : 0 < rootDeficit α s)
    (h : rootDeficit α s ≤ 2*((s.card:ℝ)-1)) : 4*π ≤ ratioAt α s := by
  apply (le_div_iff₀ hd).mpr
  linarith [mul_le_mul_of_nonneg_left h Real.pi_pos.le]

theorem simply_laced_uv (hm : AffineMarks α m) {o : J} (ho : m.count o = 1)
    (hi : LongIntegral α) (hl : ∀ i, ‖α i‖^2 = 2) :
    uv α = 4*π*((m.card:ℝ)-1)/m.card := by
  have h : (2:ℝ) ≤ m.card := by exact_mod_cast hm.size
  have hp : (0:ℝ) < m.card := by linarith
  have he : rootDeficit α m = 2*m.card := by
    rw [rootDeficit,hm.balance,norm_zero,long_squares (fun i _ => hl i)]; ring
  have eq : ratioAt α m = 4*π*((m.card:ℝ)-1)/m.card := by
    rw [ratioAt,he]; field_simp; ring
  refine (min_witness hm.size (by rw [he]; positivity) ?_).trans eq
  intro s hs hd
  rw [eq]
  have he' := long_squares (s := s) (α := α) (fun i _ => hl i)
  by_cases hz : total α s = 0
  · have hms : (m.card:ℝ) ≤ s.card := by exact_mod_cast hm.minimal ho hs hz
    rw [ratioAt,div_le_div_iff₀ hp hd,rootDeficit,he',hz,norm_zero]
    nlinarith [mul_le_mul_of_nonneg_left hms pi_pos.le]
  refine le_trans ((div_le_iff₀ hp).mpr (show 4*π*((m.card:ℝ)-1) ≤ 4*π*m.card by linarith [pi_pos]))
    (uv_ratio_four hd ?_)
  rw [rootDeficit,he']
  linarith [long_nonzero hi (fun i _ => hl i) hz]

theorem mixed_deficit (hm : AffineMarks α m) (hi : LongIntegral α)
    (hl : ∀ i, ‖α i‖^2 = 2 ∨ ‖α i‖^2 ≤ 1) {k : J} (hk : ‖α k‖^2 ≤ 1)
    {s : Multiset J} (hs : 2 ≤ s.card) : rootDeficit α s ≤ 2*((s.card:ℝ)-1) := by
  by_cases h : LongWord α s
  · have hn : total α s ≠ 0 := by
      intro hz
      obtain ⟨c,hc,he⟩ := hm.positive hs hz
      have hp : 0 < (m.count k : ℝ) := by exact_mod_cast Multiset.count_pos.mpr (hm.full k)
      have hp' : 0 < (s.count k : ℝ) := by rw [he]; positivity
      have hmem : k ∈ s := Multiset.count_pos.mp (by exact_mod_cast hp')
      linarith [h k hmem]
    rw [rootDeficit,long_squares h]
    linarith [long_nonzero hi h hn]
  unfold LongWord at h
  push Not at h
  obtain ⟨j,hj,hne⟩ := h
  obtain ⟨t,rfl⟩ := Multiset.exists_cons_of_mem hj
  have hshort := (hl j).resolve_left hne
  rw [rootDeficit,show squares α (j ::ₘ t) = ‖α j‖^2 + squares α t by simp [squares],
    Multiset.card_cons]
  push_cast
  by_cases ht : LongWord α t
  · linarith [one_short hi ht hshort,long_squares ht]
  linarith [short_squares hl ht,sq_nonneg ‖total α (j ::ₘ t)‖]

theorem mixed_uv [Fintype J] (hm : AffineMarks α m) (hi : LongIntegral α)
    (hl : ∀ i, ‖α i‖^2 = 2 ∨ ‖α i‖^2 ≤ 1) {k : J} (hk : ‖α k‖^2 ≤ 1)
    {i j : J} (he : ⟪α i, α j⟫ ≤ -1) : uv α = 4*π := by
  have hn (a : J) : ‖α a‖^2 ≤ 2 := by rcases hl a with h|h <;> linarith
  obtain ⟨s,hs,hp,hu⟩ := uv_minimum hn he
  exact le_antisymm (uv_upper he) (hu.symm ▸ uv_ratio_four hp (mixed_deficit hm hi hl hk hs))

end Toda.Cluster
