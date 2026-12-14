import Units

open Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster.Geometry

variable {I : Type} [Fintype I] [DecidableEq I] (g : Geometry I)
  {B S : Finset I} {m : ℕ} {k : I}

/-- The capped m-th neighbour is at most r precisely if the cap is
reached or at least m labels other than k are within r. -/
def NthLE (m : ℕ) (k : I) (r : ℝ) :=
  g.D ≤ r ∨ m ≤ ((univ.erase k).filter fun i => g.d k i ≤ r).card

def isolation (B : Finset I) :=
  (insert g.D ((B ×ˢ (univ \ B)).image fun p => g.d p.1 p.2)).min' (insert_nonempty _ _)

theorem nth_mono {r t : ℝ} (h : g.NthLE m k r) (hr : r ≤ t) : g.NthLE m k t := by
  rcases h with h | h
  · exact Or.inl (h.trans hr)
  right
  refine h.trans (card_le_card ?_)
  intro i hi
  exact mem_filter.mpr ⟨(mem_filter.mp hi).1,(mem_filter.mp hi).2.trans hr⟩

theorem grow (hb : g.UnitAt m B) (hk : k ∈ B) (fuel : ℕ) {r : ℝ}
    (hs : B ⊂ S) (hc : m < S.card + fuel) (ha : 2*g.a ≤ r)
    (hd : ∀ i ∈ S, g.d k i ≤ r) :
    g.NthLE m k ((3*g.K+3)^fuel * r) := by
  have hK := g.sep
  induction fuel generalizing S r with
  | zero =>
    right
    have hh : S.erase k ⊆ (univ.erase k).filter (fun i => g.d k i ≤ (3*g.K+3)^0*r) := by
      intro i hi
      obtain ⟨hne,hmem⟩ := mem_erase.mp hi
      exact mem_filter.mpr ⟨mem_erase.mpr ⟨hne,mem_univ _⟩, by simpa using hd i hmem⟩
    apply le_trans _ (card_le_card hh)
    rw [card_erase_of_mem (hs.1 hk)]
    omega
  | succ n ih =>
    have hr : 0 < r := by linarith [g.mesh]
    have hstep : r ≤ (3*g.K+3)*r := by nlinarith
    rw [pow_succ, mul_assoc]
    by_cases h : m < S.card
    · exact ih hs (by omega) (ha.trans hstep) (fun i hi => (hd i hi).trans hstep)
    by_cases hcap : g.D ≤ (3*g.K+3)*r
    · exact Or.inl (hcap.trans (le_mul_of_one_le_left (hr.le.trans hstep)
        (one_le_pow₀ (by linarith))))
    have hex : ∃ z ∉ S, g.d k z ≤ (3*g.K+3)*r := by
      by_contra! hno
      apply hb.2.2.2 S hs (not_lt.mp h)
      right
      intro i hi j hj
      have hdiam : max (g.d i j) (2*g.a) ≤ 2*r := by
        apply max_le
        · have h1 := g.tri i k j
          rw [g.symm i k] at h1
          linarith [hd i hi,hd j hj]
        · linarith
      have he := mul_le_mul_of_nonneg_left hdiam (by linarith : 0 ≤ g.K)
      constructor
      · linarith
      intro z hz w hw
      linarith [g.tri k z w, hno w hw, hd z hz]
    obtain ⟨z,hz,hz'⟩ := hex
    have hsub : B ⊂ insert z S := hs.trans_subset (subset_insert _ _)
    refine ih hsub ?_ (ha.trans hstep) ?_
    · rw [card_insert_of_notMem hz]
      omega
    · intro i hi
      rcases mem_insert.mp hi with rfl|hi
      · exact hz'
      exact (hd i hi).trans hstep

theorem tightness (hb : g.UnitAt m B) (hk : k ∈ B) :
    g.NthLE m k ((3*g.K+3)^(m-1) * (2 * max (g.isolation B) g.a)) := by
  have hK := g.sep
  have ha := g.mesh
  have hr := le_max_left (g.isolation B) g.a
  have hr' := le_max_right (g.isolation B) g.a
  have hmin : g.isolation B ∈ insert g.D ((B ×ˢ (univ \ B)).image fun p => g.d p.1 p.2) :=
    min'_mem _ _
  rcases mem_insert.mp hmin with he | he
  · exact Or.inl ((show g.D ≤ 2 * max (g.isolation B) g.a by linarith).trans
      (le_mul_of_one_le_left (by linarith) (one_le_pow₀ (by linarith))))
  obtain ⟨⟨i,j⟩,hij,hd⟩ := mem_image.mp he
  change g.d i j = g.isolation B at hd
  obtain ⟨hi,hj⟩ := mem_product.mp hij
  have hn := (mem_sdiff.mp hj).2
  have hnear (z) (hz : z ∈ B) : g.d k z ≤ g.isolation B := by
    rw [← hd]
    exact (le_mul_of_one_le_left (g.nonneg _ _) (by linarith : 1 ≤ g.K)).trans
      (g.tight_pair hb.2.2.1 hk hz hi hn)
  refine g.grow hb hk (m-1) (ssubset_insert hn) ?_ (by linarith) ?_
  · rw [card_insert_of_notMem hn]
    have := card_pos.mpr hb.1
    omega
  intro z hz
  rcases mem_insert.mp hz with rfl|hz
  · linarith [g.tri k i z,hnear i hi]
  · linarith [hnear z hz]

end Toda.Cluster.Geometry
