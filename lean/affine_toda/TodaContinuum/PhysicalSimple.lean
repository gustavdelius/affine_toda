module

public import TodaContinuum.PhysicalShift

/-! Simple transmission zeros rule out nontrivial weak Jordan blocks,
including after removal of the scalar channel. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Toda.Domain Toda.Spectrum Toda.Jordan Toda.WeakDomain
variable {ι C : Type*} [Fintype ι] [Fintype C] {V : ℝ → ι → ι → ℂ}
    {z c : ℂ} {p : C → ℕ} {q : C → ι → ℝ → Taylor}

theorem simple (pot : Potential V) (d : Channels V z p q)
    (bound : LeftBound V z (Fintype.card C)) (ord : ∀ i, p i ≤ 1) :
    rootSpace V z = {f | Graph V z f 0} := by
  ext u
  constructor
  · intro h
    rw [equivalence pot] at h
    obtain ⟨f,hf,rfl⟩ := h
    obtain ⟨T,e⟩ := extension V z
    have b : block (fun i => χ (q i)) p ≤ LinearMap.ker T := by
      apply Submodule.span_le.mpr
      rintro _ ⟨⟨i,j⟩,rfl⟩
      have r : j.val = 0 := Nat.eq_zero_of_le_zero (Nat.le_of_lt_succ (j.isLt.trans_le (ord i)))
      change T (χ (q i) j.val) = 0
      rw [r,e _ (smooth d i 0)]
      exact (relations (d.classical i)).1
    rw [(complete d bound).1] at hf
    have a : op V z f.val = 0 := by
      rw [← e _ f.property.1]
      exact b hf
    simpa only [Set.mem_ofPred_eq,map_zero] using included pot f 0 a
  · intro h
    exact ⟨1,0,h,rfl⟩

theorem shift_simple (pot : Potential V) (col : ∀ j x, ∑ i, V x i j = c) (w : ℂ)
    (d : Channels (fun x i j => V x i j + w) z p q)
    (bound : LeftBound (fun x i j => V x i j + w) z (Fintype.card C)) (ord : ∀ i, p i ≤ 1) :
    rootSpace V z = {f | Graph V z f 0} := by
  ext u
  constructor
  · intro hu
    have t := root_total pot col hu
    rw [shift_roots pot col w,simple (shift_potential pot w) d bound ord] at hu
    have g : Graph (fun x i j => V x i j + w) z u 0 := hu
    simpa only [Set.mem_ofPred_eq,add_neg_cancel_right] using shift_graph (-w) t g
  · intro h
    exact ⟨1,0,h,rfl⟩

end Toda.Physical
