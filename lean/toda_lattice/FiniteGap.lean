import CollapseGap

open Real Finset
open scoped Classical
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {A I : Type} [AddCommMonoid A]

def totals (V : Finset A) : ℕ → Finset A
  | 0 => {0}
  | n+1 => insert 0 ((V ×ˢ totals V n).image fun p => p.1 + p.2)

theorem totals_mem {n : ℕ} {V : Finset A} (s : Finset I) (v : I → A)
    (h : ∀ i ∈ s, v i ∈ V) (hn : s.card ≤ n) : ∑ i ∈ s, v i ∈ totals V n := by
  induction n generalizing s with
  | zero =>
    rw [card_eq_zero.mp (by omega : s.card = 0)]
    simp [totals]
  | succ n ih =>
    rcases s.eq_empty_or_nonempty with hs|⟨i,hi⟩
    · simp [hs,totals]
    rw [totals, ← add_sum_erase _ _ hi]
    refine mem_insert_of_mem (mem_image.mpr ⟨(v i,∑ j ∈ s.erase i, v j),mem_product.mpr
      ⟨h i hi,ih _ (fun j hj => h j (mem_erase.mp hj).2) ?_⟩,rfl⟩)
    rw [card_erase_of_mem hi]; omega

variable {J R : Type} [Fintype J] [Fintype R] {M : ℕ} {κ : ℝ} {g : GasData J R M}

def chargesSet (g : GasData J R M) :=
  univ.image g.charge ∪ univ.image g.external

theorem charge_mem {s : Finset I} {q : I → Field R} (h : Allowed g s q) :
    ∀ i ∈ s, q i ∈ chargesSet g := by
  intro i hi
  have hh : q i ∈ Set.range g.charge ∨ q i ∈ Set.range g.external := by
    rcases h with h1|⟨j,_,hj,h1⟩
    · exact Or.inl (h1 i hi)
    rcases eq_or_ne i j with rfl|hn
    · exact Or.inr hj
    exact Or.inl (h1 i hi hn)
  simpa only [chargesSet,mem_union,mem_image,mem_univ,true_and,Set.mem_range] using hh

theorem common_bound (g : GasData J R M) : ∃ Q : ℝ, 0 ≤ Q ∧
    (∀ i, ‖g.charge i‖ ≤ Q) ∧ ∀ j, ‖g.external j‖ ≤ Q := by
  let V := insert 0 ((chargesSet g).image fun x => ‖x‖)
  refine ⟨V.max' (insert_nonempty _ _),le_max' _ _ (mem_insert_self _ _),?_,?_⟩
  · intro i
    apply le_max'
    exact mem_insert_of_mem (mem_image.mpr ⟨g.charge i,mem_union_left _
      (mem_image_of_mem _ (mem_univ i)),rfl⟩)
  intro j
  apply le_max'
  exact mem_insert_of_mem (mem_image.mpr ⟨g.external j,mem_union_right _
    (mem_image_of_mem _ (mem_univ j)),rfl⟩)

theorem finite_gap (h : Below g κ) :
    ∃ t : ℝ, 2*κ < t ∧ t < 2 ∧ ∀ {I : Type} (s : Finset I) (q : I → Field R),
      2 ≤ s.card → Allowed g s q → deficit s q ≤ t*((s.card:ℝ)-1) := by
  obtain ⟨Q,hQ,_,hq⟩ := common_bound g
  have hf (j) : ‖g.external j‖^2/(4*π) ≤ Q^2/(4*π) :=
    div_le_div_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg _) (hq j) 2) (by positivity)
  obtain ⟨n,hn⟩ := large_gap h (by positivity) hf
  let V := chargesSet g
  let U := totals (V.image (fun x => ‖x‖^2)) n
  let W := totals V n
  let F := fun a : ℕ × ℝ × Field R =>
    (1/(4*π) * (a.2.1 - ‖a.2.2‖^2))/((a.1:ℝ)-1)
  let S := (range (n+1) ×ˢ U ×ˢ W).image F
  let T := insert (1+κ) (S.filter fun x => x < 2)
  let t := T.max' (insert_nonempty _ _)
  have hl : 1+κ ≤ t := le_max' _ _ (mem_insert_self _ _)
  have ht : t < 2 := by
    have hh : t ∈ T := max'_mem _ _
    rcases mem_insert.mp hh with he|he
    · linarith [h.small]
    exact (mem_filter.mp he).2
  refine ⟨t,by linarith [h.small],ht,?_⟩
  intro I s q hs ha
  have hc : (2:ℝ) ≤ s.card := by exact_mod_cast hs
  have hp : 0 < (s.card:ℝ)-1 := by linarith
  rcases lt_or_ge n s.card with hd|hd
  · exact (hn s q hd ha).trans (mul_le_mul_of_nonneg_right hl hp.le)
  apply (div_le_iff₀ hp).mp
  apply le_max'
  refine mem_insert_of_mem (mem_filter.mpr ⟨?_,(div_lt_iff₀ hp).mpr (h.strict s q hs ha)⟩)
  refine mem_image.mpr ⟨(s.card,∑ i ∈ s, ‖q i‖^2,∑ i ∈ s, q i),?_,rfl⟩
  refine mem_product.mpr ⟨mem_range.mpr (by omega),mem_product.mpr
    ⟨totals_mem s _ ?_ hd,totals_mem s q (charge_mem ha) hd⟩⟩
  exact fun i hi => mem_image.mpr ⟨q i,charge_mem ha i hi,rfl⟩

end Toda.Cluster
