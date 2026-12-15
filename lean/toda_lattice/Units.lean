import Nested

open Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {I : Type} [Fintype I] [DecidableEq I]

/-- Labels may coincide. D is the cap on pair distances. -/
structure Geometry (I : Type) where
  d : I → I → ℝ
  a : ℝ
  K : ℝ
  D : ℝ
  mesh : 0 < a
  sep : 2 ≤ K
  diag : ∀ i, d i i = 0
  symm : ∀ i j, d i j = d j i
  tri : ∀ i j k, d i k ≤ d i j + d j k
  cap : ∀ i j, d i j ≤ D

namespace Geometry

variable (g : Geometry I) {S B U : Finset I} {m : ℕ}

def Tight (S : Finset I) : Prop :=
  S.card ≤ 1 ∨ ∀ i ∈ S, ∀ j ∈ S,
    g.K * max (g.d i j) (2*g.a) ≤ g.D ∧
    ∀ z ∈ S, ∀ w ∉ S, g.K * max (g.d i j) (2*g.a) ≤ g.d z w

def UnitAt (m : ℕ) (B : Finset I) : Prop :=
  B.Nonempty ∧ B.card ≤ m ∧ g.Tight B ∧
    ∀ S, B ⊂ S → S.card ≤ m → ¬g.Tight S

omit [Fintype I] [DecidableEq I] in
theorem nonneg (i j : I) : 0 ≤ g.d i j := by
  have h := g.tri i j i
  rw [g.diag,g.symm j i] at h
  linarith

omit [Fintype I] [DecidableEq I] in
theorem tight_pair (h : g.Tight S) {i j z w : I} (hi : i ∈ S) (hj : j ∈ S)
    (hz : z ∈ S) (hw : w ∉ S) : g.K * g.d i j ≤ g.d z w := by
  rcases h with h | h
  · rw [Finset.card_le_one.mp h i hi j hj, g.diag, mul_zero]
    exact g.nonneg _ _
  exact (mul_le_mul_of_nonneg_left (le_max_left _ _) (by linarith [g.sep])).trans
    ((h _ hi _ hj).2 _ hz _ hw)

omit [Fintype I] [DecidableEq I] in
theorem laminar (hb : g.Tight B) (hu : g.Tight U) (k : I) (hk : k ∈ B) (hk' : k ∈ U) :
    B ⊆ U ∨ U ⊆ B := by
  by_contra! h
  obtain ⟨i,hi,hi'⟩ := not_subset.mp h.1
  obtain ⟨j,hj,hj'⟩ := not_subset.mp h.2
  have h1 := g.tight_pair hb hk hi hk hj'
  have h2 := g.tight_pair hu hk' hj hk' hi'
  have hp : 0 < g.d k j := by
    rcases hb with hb | hb
    · exact False.elim (hi' ((Finset.card_le_one.mp hb k hk i hi) ▸ hk'))
    exact lt_of_lt_of_le (mul_pos (by linarith [g.sep])
      ((by linarith [g.mesh] : 0 < 2*g.a).trans_le (le_max_right _ _)))
        ((hb _ hk _ hi).2 _ hk _ hj')
  linarith [mul_le_mul_of_nonneg_right g.sep hp.le,
    mul_le_mul_of_nonneg_right g.sep (g.nonneg k i)]

omit [Fintype I] [DecidableEq I] in
theorem unit_unique (hb : g.UnitAt m B) (hu : g.UnitAt m U)
    (k : I) (hk : k ∈ B) (hk' : k ∈ U) : B = U := by
  rcases g.laminar hb.2.2.1 hu.2.2.1 k hk hk' with h|h
  · exact Finset.Subset.antisymm h (by
      by_contra hn
      exact hb.2.2.2 _ ⟨h,hn⟩ hu.2.1 hu.2.2.1)
  · exact Finset.Subset.antisymm (by
      by_contra hn
      exact hu.2.2.2 _ ⟨h,hn⟩ hb.2.1 hb.2.2.1) h

omit [DecidableEq I] in
theorem partition (hm : 1 ≤ m) (k : I) : ∃! B, g.UnitAt m B ∧ k ∈ B := by
  classical
  let s := univ.filter fun B : Finset I => k ∈ B ∧ B.card ≤ m ∧ g.Tight B
  have h : ({k} : Finset I) ∈ s := mem_filter.mpr ⟨mem_univ _,mem_singleton_self _, by simpa using hm, Or.inl (by simp)⟩
  obtain ⟨B,hb,hmax⟩ := exists_max_image s Finset.card ⟨_,h⟩
  obtain ⟨hk,hc,ht⟩ := (mem_filter.mp hb).2
  have hu : g.UnitAt m B := by
    refine ⟨⟨_,hk⟩,hc,ht,?_⟩
    intro U hU hU' ht'
    exact (card_lt_card hU).not_ge (hmax U (mem_filter.mpr
      ⟨mem_univ _,hU.1 hk,hU',ht'⟩))
  exact ⟨B,⟨hu,hk⟩,fun U hU => g.unit_unique hU.1 hu k hU.2 hk⟩

end Geometry
end Toda.Cluster
