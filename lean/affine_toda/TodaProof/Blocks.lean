module

public import TodaProof.WeakRoots

/-! The actual action on the L² basis and the simple-zero criterion. -/
@[expose] public section
noncomputable section
namespace Toda.WeakDomain
open Toda.Spectrum Toda.Control Toda.Domain Toda.Jordan Submodule

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ}
  {k : ι → ℂ} {p : Closed k → ℕ} {q : Closed k → ι → ℝ → Taylor}
  (pot : Potential V) (d : Channels V z p q)

include pot d in
theorem block_head (c : Closed k) (hc : 0 < p c) :
    Graph V z (classVector d ⟨c,0,hc⟩) 0 := by
  have e := included pot (representative d ⟨c,0,hc⟩) 0 (relations (d.classical c)).1
  rw [map_zero] at e
  exact e

include pot d in
theorem block_step (c : Closed k) (j : ℕ) (hj : j+1 < p c) :
    Graph V z (classVector d ⟨c,j+1,hj⟩) (classVector d ⟨c,j,by omega⟩) :=
  included pot (representative d ⟨c,j+1,hj⟩) (representative d ⟨c,j,by omega⟩)
    ((relations (d.classical c)).2 j)

include pot d in
theorem simple_iff (a : Exponential V z k) (hk : ∀ i, 0 ≤ (k i).re) :
    (∀ u ∈ rootSpace V z, Graph V z u 0) ↔ ∀ c, p c ≤ 1 := by
  have bd := incoming_bound pot a hk
  constructor
  · intro all c
    by_contra! hp
    let f := representative d ⟨c,1,hp⟩
    have mem : toClasses f ∈ rootSpace V z := by
      rw [(jordan_chains pot a hk d).1]
      exact subset_span (show classVector d ⟨c,1,hp⟩ ∈ Set.range (classVector d) from ⟨_,rfl⟩)
    have g := all _ mem
    have h : Graph V z (toClasses f) (toClasses (0 : admissible ι)) := by rwa [map_zero]
    obtain ⟨y,eq,hy⟩ := realized pot _ h
    have t : y = f := classes_injective eq
    rw [t] at hy
    have e : χ (q c) 0 = 0 := ((relations (d.classical c)).2 0).symm.trans hy
    exact (heads d).ne_zero c e
  · intro small u hu
    rw [equivalence pot] at hu
    obtain ⟨f,hf,rfl⟩ := hu
    obtain ⟨T,hT⟩ := extension V z
    have sub : block (fun c => χ (q c)) p ≤ LinearMap.ker T := by
      apply span_le.mpr
      rintro _ ⟨⟨c,j⟩,rfl⟩
      change T (χ (q c) j.val) = 0
      have e : j.val = 0 := Nat.eq_zero_of_le_zero (by have := small c; omega)
      rw [e,hT _ (smooth d c 0),(relations (d.classical c)).1]
    rw [(complete d bd).1] at hf
    have e := (hT f.val f.property.1).symm.trans (LinearMap.mem_ker.mp (sub hf))
    have v := included pot f 0 e
    rwa [map_zero] at v

end Toda.WeakDomain
