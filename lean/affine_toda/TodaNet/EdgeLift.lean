module

public import TodaProof.Operator

/-! For channels of length zero or one, only a single lift of each
surviving head is needed. The two ends may use different channel orders. -/
@[expose] public section
noncomputable section
namespace Toda.SimpleNet
open Submodule

theorem exhaust {M : Type*} [AddCommGroup M] [Module ℂ M] (T : Module.End ℂ M)
    (L R B D : Submodule ℂ M) (le : R ≤ L) (hl : D ≤ L)
    (hk : LinearMap.ker T ⊓ L ≤ B ⊔ D) (hr : B ≤ R) (he : Disjoint D R)
    (sol : B ≤ LinearMap.ker T) (lift : B ≤ D.map T) :
    Jordan.root T R = (B : Set M) := by
  ext x
  constructor
  · rintro ⟨hadm,n,hn⟩
    change x ∈ B
    induction n generalizing x with
    | zero =>
      change x = 0 at hn
      rw [hn]
      exact zero_mem _
    | succ n ih =>
      have e : T x ∈ B := by
        apply ih
        · intro j
          simpa only [pow_succ, mul_apply_eq_comp] using hadm (j+1)
        · rwa [pow_succ, mul_apply_eq_comp] at hn
      obtain ⟨y,hy,eq⟩ := lift e
      have hx : x ∈ R := hadm 0
      have z : x-y ∈ LinearMap.ker T ⊓ L :=
        ⟨by change T (x-y) = 0; rw [map_sub, eq, sub_self], L.sub_mem (le hx) (hl hy)⟩
      have q : x ∈ B ⊔ D := by
        have m : y ∈ B ⊔ D := (show D ≤ B ⊔ D from le_sup_right) hy
        simpa only [sub_add_cancel] using (B ⊔ D).add_mem (hk z) m
      obtain ⟨a,ha,b,hb,rfl⟩ := mem_sup.mp q
      have eb : b ∈ R := by simpa using R.sub_mem hx (hr ha)
      rw [disjoint_def.mp he b hb eb, add_zero]
      exact ha
  · intro hx
    have h : T x = 0 := sol hx
    refine ⟨?_,1,by rwa [pow_one]⟩
    rintro (_|n)
    · exact hr hx
    · rw [pow_succ,mul_apply_eq_comp,h,map_zero]
      exact zero_mem _

end Toda.SimpleNet
