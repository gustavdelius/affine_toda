import GramSpace
open Real Finset
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.OS.Gram

variable {K : Kernel} (h : ∀ i j, K i j = K j i)

def atom (k : ℕ) (a : ℂ) : Space := lp.single 2 k a

theorem expand (x : Space) (n : ℕ) (hx : ∀ k, n ≤ k → x k = 0) :
    ∑ k ∈ range n, atom k (x k) = x := by
  apply lp.ext
  funext i
  simp only [atom,lp.coeFn_sum,Finset.sum_apply,lp.single_apply,Pi.single_apply]
  by_cases hi : i < n
  · simp [hi]
  simp [hi,hx i (le_of_not_gt hi)]

def generated (h : ∀ i j, K i j = K j i) := Submodule.span ℂ (Set.range (state h))

theorem state_mem (i : ℕ) : state h i ∈ generated h := Submodule.subset_span ⟨i,rfl⟩

theorem silent (h : ∀ i j, K i j = K j i) (i k : ℕ) (hk : value K k = 0) :
    state h i k = 0 := by simp [apply_state,entry,hk]

theorem atom_mem (k : ℕ) (hk : value K k ≠ 0) (z : ℂ) : atom k z ∈ generated h := by
  induction k using Nat.strong_induction_on generalizing z with
  | ind k ih =>
    let p := pivot K k
    let u := state h p.i + (p.c:ℂ) • state h p.j
    have hu : u ∈ generated h := (generated h).add_mem (state_mem h _)
      ((generated h).smul_mem _ (state_mem h _))
    have he (i : ℕ) : u i = ((entry K p.i i + p.c * entry K p.j i : ℝ):ℂ) := by
      push_cast
      rfl
    have hu0 : u k ≠ 0 := by rw [he]; exact Complex.ofReal_ne_zero.mpr (pivot_head h hk)
    have hu' (i : ℕ) (hi : k+1 ≤ i) : u i = 0 := by
      rw [he]; exact Complex.ofReal_eq_zero.mpr (pivot_tail h hk hi)
    have ha : ∑ i ∈ range k, atom i (u i) ∈ generated h := by
      refine (generated h).sum_mem fun i hi => ?_
      by_cases h0 : value K i = 0
      · have h' : u i = 0 := by simp [he,entry,h0]
        simp [h',atom]
      exact ih i (mem_range.mp hi) h0 _
    have hb := expand u (k+1) hu'
    rw [sum_range_succ] at hb
    have hc : atom k (u k) ∈ generated h := by
      rw [eq_sub_of_add_eq' hb]
      exact (generated h).sub_mem hu ha
    have hd := (generated h).smul_mem (z / u k) hc
    rw [atom,← lp.single_smul,smul_eq_mul,div_mul_cancel₀ _ hu0] at hd
    exact hd

theorem fundamental_mem (i : ℕ) : fundamental K (state h i) ∈ generated h := by
  let y := fundamental K (state h i)
  have he (l : ℕ) : y l = (polarity K l:ℂ) * (entry K i l:ℂ) := rfl
  have hz (k : ℕ) (hk : 2*i+2 ≤ k) : y k = 0 := by simp [he,finite_row h i hk]
  change y ∈ _
  rw [← expand y _ hz]
  apply (generated h).sum_mem
  intro k _
  by_cases hk : value K k = 0
  · simp [atom,he,entry,hk]
  exact atom_mem h k hk _

def space (h : ∀ i j, K i j = K j i) := (generated h).topologicalClosure

theorem invariant {x : Space} (hx : x ∈ space h) : fundamental K x ∈ space h := by
  have he : generated h ≤ (generated h).comap (fundamental K).toLinearMap := by
    apply Submodule.span_le.mpr
    rintro _ ⟨i,rfl⟩
    exact fundamental_mem h i
  have hu : generated h ≤ (space h).comap (fundamental K).toLinearMap := by
    intro y hy
    exact (generated h).le_topologicalClosure (show fundamental K y ∈ generated h from he hy)
  exact (generated h).topologicalClosure_minimal hu ((generated h).isClosed_topologicalClosure.preimage (fundamental K).continuous) hx

end Toda.OS.Gram
