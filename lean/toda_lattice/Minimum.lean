import Existence
open Real Filter Topology Finset MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {J R : Type} [Fintype R] {M : ℕ} {β : ℝ}

open scoped Classical

variable [Fintype J] {α : J → Field R}

def boundedWords (J : Type) [Fintype J] : ℕ → Finset (Multiset J)
  | 0 => {0}
  | n+1 => insert 0 ((univ ×ˢ boundedWords J n).image fun p => p.1 ::ₘ p.2)

theorem boundedWords_mem {s : Multiset J} {n : ℕ} (h : s.card ≤ n) : s ∈ boundedWords J n := by
  induction n generalizing s with
  | zero =>
    have := Multiset.card_eq_zero.mp (show s.card = 0 by omega)
    simp [this,boundedWords]
  | succ n ih =>
    rw [boundedWords]
    by_cases hs : s = 0
    · simp [hs]
    obtain ⟨i,hi⟩ := Multiset.exists_mem_of_ne_zero hs
    obtain ⟨t,rfl⟩ := Multiset.exists_cons_of_mem hi
    rw [Multiset.card_cons] at h
    exact mem_insert_of_mem (mem_image.mpr ⟨(i,t),
      mem_product.mpr ⟨mem_univ i,ih (show t.card ≤ n by omega)⟩,rfl⟩)

omit [Fintype J] in
theorem rootDeficit_le (hn : ∀ j, ‖α j‖^2 ≤ 2) (s : Multiset J) :
    rootDeficit α s ≤ 2*s.card := by
  refine (sub_le_self _ (sq_nonneg _)).trans ?_
  change squares α s ≤ 2*s.card
  induction s using Multiset.induction_on with
  | empty => simp [squares]
  | cons i s ih =>
    simp only [squares,Multiset.map_cons,Multiset.sum_cons,Multiset.card_cons,
      Nat.cast_add,Nat.cast_one] at *
    linarith [hn i]

def ratioAt (α : J → Field R) (s : Multiset J) :=
  8*π*((s.card:ℝ)-1) / rootDeficit α s

omit [Fintype J] in
theorem ratio_lower (hn : ∀ j, ‖α j‖^2 ≤ 2) {s : Multiset J} (hs : 2 ≤ s.card)
    (hp : 0 < rootDeficit α s) : 2*π ≤ ratioAt α s := by
  have ht : (2:ℝ) ≤ s.card := by exact_mod_cast hs
  apply (le_div_iff₀ hp).mpr
  nlinarith [mul_le_mul_of_nonneg_left (rootDeficit_le hn s) Real.pi_pos.le,
    mul_le_mul_of_nonneg_left ht Real.pi_pos.le]

omit [Fintype J] in
theorem min_witness {t : Multiset J} (ht : 2 ≤ t.card) (hp : 0 < rootDeficit α t)
    (hm : ∀ s : Multiset J, 2 ≤ s.card → 0 < rootDeficit α s → ratioAt α t ≤ ratioAt α s) :
    uv α = ratioAt α t := by
  refine le_antisymm (uv_le ht hp) (le_csInf ⟨_,t,ht,hp,rfl⟩ ?_)
  rintro _ ⟨s,hs,hd,rfl⟩
  exact hm s hs hd

theorem uv_minimum (hn : ∀ j, ‖α j‖^2 ≤ 2) {i j : J} (he : ⟪α i, α j⟫ ≤ -1) :
    ∃ t : Multiset J, 2 ≤ t.card ∧ 0 < rootDeficit α t ∧ uv α = ratioAt α t := by
  by_cases hb : ∀ s : Multiset J, 2 ≤ s.card → 0 < rootDeficit α s → 4*π ≤ ratioAt α s
  · let s : Multiset J := i ::ₘ j ::ₘ 0
    have hd : rootDeficit α s = -2 * ⟪α i, α j⟫ := by
      simp [rootDeficit,s,squares,total,norm_add_sq_real]
    have hc : s.card = 2 := by simp [s]
    have hp : 0 < rootDeficit α s := by linarith
    have hu : ratioAt α s ≤ 4*π := by
      apply (div_le_iff₀ hp).mpr
      rw [hc]
      push_cast
      nlinarith [mul_le_mul_of_nonneg_left (show 2 ≤ rootDeficit α s by linarith) Real.pi_pos.le]
    exact ⟨s,hc.ge,hp,min_witness hc.ge hp (fun t ht h => hu.trans (hb t ht h))⟩
  push Not at hb
  obtain ⟨s,hs,hd,hu⟩ := hb
  let c := ratioAt α s
  have hc : 0 ≤ c := (show 0 ≤ 2*π by positivity).trans (ratio_lower hn hs hd)
  have hp : 0 < 4*π-c := sub_pos.mpr hu
  obtain ⟨N,hN⟩ := exists_nat_gt (4*π/(4*π-c))
  have bound (t : Multiset J) (ht : 0 < rootDeficit α t) (h : ratioAt α t ≤ c) :
      t.card ≤ N := by
    have h₁ := (div_le_iff₀ ht).mp h
    have h₂ := mul_le_mul_of_nonneg_left (rootDeficit_le hn t) hc
    have h₃ := (div_lt_iff₀ hp).mp hN
    have h₄ : (t.card:ℝ)*(4*π-c) < N*(4*π-c) := by linarith
    exact_mod_cast (lt_of_mul_lt_mul_right h₄ hp.le).le
  let A := (boundedWords J N).filter (fun t => 2 ≤ t.card ∧ 0 < rootDeficit α t)
  have hs' : s ∈ A := mem_filter.mpr ⟨boundedWords_mem (bound s hd le_rfl),hs,hd⟩
  obtain ⟨t,ht,hm⟩ := exists_min_image A (ratioAt α) ⟨s,hs'⟩
  obtain ⟨_,ht',ht''⟩ := mem_filter.mp ht
  refine ⟨t,ht',ht'',min_witness ht' ht'' (fun u hus hud => ?_)⟩
  rcases le_total c (ratioAt α u) with h|h
  · exact (hm _ hs').trans h
  exact hm _ (mem_filter.mpr ⟨boundedWords_mem (bound u hud h),hus,hud⟩)

theorem uv_bounds (hn : ∀ j, ‖α j‖^2 ≤ 2) {i j : J} (he : ⟪α i, α j⟫ ≤ -1) :
    2*π ≤ uv α ∧ uv α ≤ 4*π := by
  obtain ⟨s,hs,hp,hm⟩ := uv_minimum hn he
  exact ⟨hm.symm ▸ ratio_lower hn hs hp,uv_upper he⟩

end Toda.Cluster
