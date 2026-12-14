import LinkScore

open Finset Equiv Toda.Cylinder Toda.NN
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {N M T W m : ℕ} {a D l u : ℝ} {x : Labels N M → Site T W}

def Spaced (a D : ℝ) (x : Labels N M → Site T W) :=
  ∀ i j : Fin M, i ≠ j → D ≤ reg a (x (.inr i)) (x (.inr j))

def Close (a l : ℝ) (m : ℕ) (x : Labels N M → Site T W) (i : Labels N M) (u : ℝ) :=
  0 ≤ u ∧ (0 < u → ∃ s : Finset (Labels N M), m ≤ s.card ∧
    ∀ j ∈ s, j ≠ i ∧ u ≤ edgeLog a l m (x i) (x j))

theorem radius_close (ha : 0 < a) (hD : 0 < D) (hl : 0 < l)
    (x : Labels N M → Site T W) (hm : 1 ≤ m) (hc : inflation m * l ≤ D)
    (i : Labels N M) :
    let g := sites ha hD x
    Close a l m x i (selfLog a l (g.radius l (g.partOf hm i))) := by
  intro g
  refine ⟨selfLog_nonneg _ _ _,fun hu => ?_⟩
  obtain ⟨s,hs,h⟩ := sites_close ha hD x hm hc i (selfLog_active ha hu)
  exact ⟨s,hs,fun j hj => ⟨(h j hj).1,selfLog_le ha hl _ _ (h j hj).2⟩⟩

theorem left_count (s : Finset (Labels N M)) (h : ∀ j, Sum.inr j ∉ s) :
    s.toLeft.card = s.card := by
  have he : s.toRight = ∅ := by ext; simp [h]
  have hh := card_toLeft_add_card_toRight (u := s)
  rwa [he,card_empty,add_zero] at hh

theorem moving_gain (i : Fin N) (h : Close a l m x (.inl i) u) :
    (m:ℝ)/(m+1) * u ≤ average (fun p => min (score a l m x p (.inl i)) u) := by
  let f := fun p => min (score a l m x p (.inl i)) u
  have hf (p) : 0 ≤ f p := le_min (score_nonneg _ _ _ _ _ _) h.1
  have hf' : 0 ≤ average f := le_trans (average_const 0).symm.le (average_mono hf)
  rcases h.1.eq_or_lt with hu|hu
  · change _ ≤ average f
    rw [← hu,mul_zero]
    exact hf'
  obtain ⟨s,hs,he⟩ := h.2 hu
  by_cases hh : ∃ j, Sum.inr j ∈ s
  · obtain ⟨j,hj⟩ := hh
    have hb (p : Perm (Fin N)) : u ≤ f p :=
      le_min ((he _ hj).2.trans (score_lead _ _ _ _ p _ _ trivial)) le_rfl
    have hc : (m:ℝ)/(m+1) ≤ 1 := (div_le_one (by positivity)).mpr (by linarith)
    exact (mul_le_of_le_one_left h.1 hc).trans ((average_const u).symm.le.trans (average_mono hb))
  have h0 : i ∉ s.toLeft := fun hi => (he _ (mem_toLeft.mp hi)).1 rfl
  have hc : m < (insert i s.toLeft).card := by
    rw [card_insert_of_notMem h0,left_count s (not_exists.mp hh)]
    omega
  apply predecessor_gain (mem_insert_self i _) hc h.1 f hf
  intro p j hj hp
  have hn : j ≠ i := fun h => by rw [h] at hp; exact lt_irrefl _ hp
  have hm := he _ (mem_toLeft.mp ((mem_insert.mp hj).resolve_left hn))
  exact le_min (hm.2.trans (score_lead _ _ _ _ p _ _ hp)) le_rfl

theorem fixed_gain (ha : 0 < a) (hc : inflation m*l ≤ D) (h : Spaced a D x)
    (i : Fin M) (hi : Close a l m x (.inr i) u) (p : Perm (Fin N)) :
    m*u ≤ ∑ j : Fin N, score a l m x p (.inl j) := by
  have hn (j : Fin N) := score_nonneg a l m x p (.inl j)
  rcases hi.1.eq_or_lt with hu|hu
  · rw [← hu,mul_zero]; exact sum_nonneg (fun j _ => hn j)
  obtain ⟨s,hs,he⟩ := hi.2 hu
  have hh (j) : Sum.inr j ∉ s := by
    intro hj
    have hd := h i j (by rintro rfl; exact (he _ hj).1 rfl)
    have hl := (he _ hj).2
    rw [edgeLog,max_eq_left ((div_le_one (reg_pos ha _ _)).mpr (hc.trans hd)),Real.log_one] at hl
    linarith
  calc
    _ ≤ ∑ _j ∈ s.toLeft, u := by
      rw [sum_const,nsmul_eq_mul,left_count s hh]
      exact mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hs) hu.le
    _ ≤ ∑ j ∈ s.toLeft, score a l m x p (.inl j) := by
      apply sum_le_sum
      intro j hj
      have hb := (he _ (mem_toLeft.mp hj)).2
      rw [edgeLog,reg,periodicDist,dist_comm] at hb
      exact hb.trans (score_lead a l m x p (.inl j) (.inr i) trivial)
    _ ≤ _ := sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun j _ _ => hn j)

end Toda.Cluster
