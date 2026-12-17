import UniformCluster

open Real Finset Toda.NN
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {J R I : Type} [Fintype R] {M : ℕ} {κ : ℝ}

def deficit (s : Finset I) (q : I → Field R) :=
  1/(4*π) * ((∑ i ∈ s, ‖q i‖^2) - ‖∑ i ∈ s, q i‖^2)

def Allowed (g : GasData J R M) (s : Finset I) (q : I → Field R) :=
  (∀ i ∈ s, q i ∈ Set.range g.charge) ∨
  ∃ j ∈ s, q j ∈ Set.range g.external ∧ ∀ i ∈ s, i ≠ j → q i ∈ Set.range g.charge

/-- Strict collapse inequalities on finite multisets of internal charges with
at most one of the prescribed external charges. -/
structure Below (g : GasData J R M) (κ : ℝ) : Prop where
  nonneg : 0 ≤ κ
  small : κ < 1
  bulk : ∀ j, ‖g.charge j‖^2/(4*π) ≤ 2*κ
  strict : ∀ {I : Type} (s : Finset I) (q : I → Field R), 2 ≤ s.card → Allowed g s q →
    deficit s q < 2*((s.card:ℝ)-1)

variable {g : GasData J R M}

theorem below_vacuum (h : Below g κ) : Below (vacuum g) κ := by
  refine ⟨h.nonneg,h.small,h.bulk,?_⟩
  intro I s q hn ha
  apply h.strict s q hn
  rcases ha with he|⟨i,_,⟨j,_⟩,_⟩
  · exact Or.inl he
  exact Fin.elim0 j

theorem allowed_labels {N : ℕ} (g : GasData J R M) (j : Fin N → J) (s : Finset (Labels N M))
    (hs : s.toRight.card ≤ 1) : Allowed g s (g.charges j) := by
  rcases s.toRight.eq_empty_or_nonempty with h|⟨k,hk⟩
  · left
    rintro (i|i) hi
    · exact ⟨j i,rfl⟩
    have he := mem_toRight.mpr hi
    rw [h] at he
    exact False.elim (notMem_empty _ he)
  right
  refine ⟨.inr k,mem_toRight.mp hk,⟨k,rfl⟩,?_⟩
  rintro (i|i) hi he
  · exact ⟨j i,rfl⟩
  exact False.elim (he (congrArg Sum.inr (card_le_one.mp hs i (mem_toRight.mpr hi) k hk)))

theorem deficit_le {s : Finset I} {q : I → Field R} (h : Below g κ) (ha : Allowed g s q)
    {E : ℝ} (he : 0 ≤ E) (hf : ∀ j, ‖g.external j‖^2/(4*π) ≤ E) :
    deficit s q ≤ 2*κ*s.card + E := by
  classical
  have hu (i) (hi : q i ∈ Set.range g.charge) : ‖q i‖^2 / (4*π) ≤ 2*κ := by
    obtain ⟨j,hj⟩ := hi
    rw [← hj]
    exact h.bulk j
  have hb : deficit s q ≤ ∑ i ∈ s, ‖q i‖^2/(4*π) := by
    rw [deficit,one_div,inv_mul_eq_div,← sum_div]
    exact div_le_div_of_nonneg_right (sub_le_self _ (sq_nonneg _)) (by positivity)
  refine hb.trans ?_
  rcases ha with h1|⟨j,hj,⟨k,hk⟩,h1⟩
  · refine (sum_le_sum fun i hi => hu i (h1 i hi)).trans ?_
    rw [sum_const,nsmul_eq_mul,mul_comm]
    exact le_add_of_nonneg_right he
  rw [← sum_erase_add _ _ hj]
  refine add_le_add ?_ (by rw [← hk]; exact hf k)
  refine (sum_le_sum fun i hi => hu i (h1 i (mem_erase.mp hi).2 (mem_erase.mp hi).1)).trans ?_
  rw [sum_const,nsmul_eq_mul,mul_comm]
  exact mul_le_mul_of_nonneg_left (Nat.cast_le.mpr (card_le_card (erase_subset _ _)))
    (mul_nonneg (by norm_num) h.nonneg)

theorem large_gap (h : Below g κ) {E : ℝ} (he : 0 ≤ E)
    (hf : ∀ j, ‖g.external j‖^2/(4*π) ≤ E) :
    ∃ n : ℕ, ∀ {I : Type} (s : Finset I) (q : I → Field R), n < s.card → Allowed g s q →
      deficit s q ≤ (1+κ)*((s.card:ℝ)-1) := by
  have hk : 0 < 1-κ := sub_pos.mpr h.small
  obtain ⟨n,hn⟩ := exists_nat_gt ((E+1+κ)/(1-κ))
  refine ⟨n,?_⟩
  intro I s q hs ha
  have hh := (div_lt_iff₀ hk).mp (hn.trans (Nat.cast_lt.mpr hs))
  linarith [deficit_le h ha he hf]

end Toda.Cluster
