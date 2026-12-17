module

public import TodaMultiplicity.RankPower

/-! A chain of length k+1 starts at a root vector and terminates at
a nonzero eigenvector in position k. Each step is an equality on the
domain of the generator. -/
@[expose] public section
noncomputable section
namespace Toda.Mult

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {A B : E →ₗ.[ℂ] E} {z : ℂ} {k : ℕ}

def JordanChain (A : E →ₗ.[ℂ] E) (z : ℂ) (k : ℕ) : Prop :=
  ∃ v : ℕ → A.domain,
    (∀ i, i ≤ k → -A (v i) - z • (v i : E) = (v (i+1) : E)) ∧
    (v k : E) ≠ 0 ∧ (v (k+1) : E) = 0

theorem chain_ker (v : ℕ → B.domain) (n : ℕ)
    (step : ∀ i, i < n → B (v i) = (v (i+1) : E)) :
    (v 0 : E) ∈ kerPower B n ↔ (v n : E) = 0 := by
  induction n generalizing v with
  | zero => rw [kerPower,Submodule.mem_bot]
  | succ n ih =>
    have d := (v 0).property
    rw [kerPower_succ]
    have e : B (v 0) ∈ kerPower B n ↔ (v (n+1) : E) = 0 := by
      rw [step 0 (Nat.succ_pos _)]
      exact ih (fun i => v (i+1)) (fun i hi => step (i+1) (Nat.succ_lt_succ hi))
    exact ⟨fun h => e.mp h.choose_spec,fun h => ⟨d,e.mpr h⟩⟩

theorem chain_exists (x : E) (hx : x ∈ kerPower B (k+1)) :
    ∃ v : ℕ → B.domain, (v 0 : E) = x ∧
      (∀ i, i ≤ k → B (v i) = (v (i+1) : E)) ∧ (v (k+1) : E) = 0 := by
  induction k generalizing x with
  | zero =>
    obtain ⟨d,h⟩ := (kerPower_succ 0).mp hx
    rw [kerPower,Submodule.mem_bot] at h
    refine ⟨fun i => Nat.casesOn (motive := fun _ => B.domain) i ⟨x,d⟩ (fun _ => 0),rfl,?_,rfl⟩
    intro i hi
    obtain rfl := Nat.eq_zero_of_le_zero hi
    exact h
  | succ k ih =>
    obtain ⟨d,h⟩ := (kerPower_succ (k+1)).mp hx
    obtain ⟨v,p,s,q⟩ := ih _ h
    refine ⟨fun i => Nat.casesOn (motive := fun _ => B.domain) i ⟨x,d⟩ v,rfl,?_,q⟩
    rintro (_|i) hi
    · exact p.symm
    · exact s i (Nat.le_of_succ_le_succ hi)

theorem shift_apply (A : E →ₗ.[ℂ] E) (z : ℂ) (x : A.domain) :
    shift A z x = -A x - z • (x : E) := by
  change (-z) • (x : E) + -A x = _
  rw [neg_smul,sub_eq_add_neg,add_comm]

theorem chain_iff :
    JordanChain A z k ↔ ∃ x, x ∈ kerPower (shift A z) (k+1) ∧ x ∉ kerPower (shift A z) k := by
  constructor
  · rintro ⟨v,s,ne,h⟩
    have u (i) (hi : i ≤ k) : shift A z (v i) = (v (i+1) : E) :=
      (shift_apply A z (v i)).trans (s i hi)
    exact ⟨_,(chain_ker (B := shift A z) v _ (fun i hi => u i (Nat.le_of_lt_succ hi))).mpr h,
      fun a => ne ((chain_ker (B := shift A z) v k (fun i hi => u i hi.le)).mp a)⟩
  · rintro ⟨x,h,n⟩
    obtain ⟨v,p,s,q⟩ := chain_exists x h
    refine ⟨v,fun i hi => (shift_apply A z (v i)).symm.trans (s i hi),?_,q⟩
    intro a
    apply n
    rw [← p]
    exact (chain_ker v k (fun i hi => s i hi.le)).mpr a

theorem sharp_chain (ne : kerPower (shift A z) k ≠ rootSpace A z)
    (full : kerPower (shift A z) (k+1) = rootSpace A z) :
    JordanChain A z k ∧ ∀ n, JordanChain A z n → n ≤ k := by
  constructor
  · rw [chain_iff,full]
    by_contra! e
    exact ne (le_antisymm (le_iSup (kerPower (shift A z)) k) fun x hx => e x hx)
  intro n h
  obtain ⟨x,p,q⟩ := chain_iff.mp h
  by_contra! lt
  apply q
  apply kerPower_mono (shift A z) (Nat.succ_le_of_lt lt)
  rw [full]
  exact le_iSup (kerPower (shift A z)) (n+1) p

end Toda.Mult
