module

public import TodaSpectral.Chains

/-! Algebraic reduction of root-space exhaustion. The ambient space models
left-admissible solutions, R the extra condition at the right end. The first
omitted coefficient in each channel is the obstruction to a further lift. -/
@[expose] public section
noncomputable section
namespace Toda.Jordan
open Submodule

variable {ι V : Type*} [AddCommGroup V] [Module ℂ V]
variable {T : Module.End ℂ V} {w : ι → ℕ → V} {p : ι → ℕ}

def edge (w : ι → ℕ → V) (p : ι → ℕ) :=
  span ℂ (Set.range (fun i => w i (p i)))

theorem through_edge (i : ι) {j : ℕ} (hj : j ≤ p i) :
    w i j ∈ block w p ⊔ edge w p := by
  rcases hj.eq_or_lt with rfl | lt
  · exact (show edge w p ≤ block w p ⊔ edge w p from le_sup_right)
      (subset_span (Set.mem_range_self i))
  · exact (show block w p ≤ block w p ⊔ edge w p from le_sup_left)
      (subset_span ⟨⟨i, j, lt⟩,rfl⟩)

theorem lifted (h : Chains T w) (p : ι → ℕ) :
    block w p ≤ (block w p ⊔ edge w p).map T := by
  apply span_le.mpr
  rintro _ ⟨⟨i,j⟩,rfl⟩
  exact ⟨w i (j.val+1), through_edge i j.isLt, h.step _ _⟩

/-- If the incoming solutions span the kernel and the first excluded terms
are independent of the admissible space, no new admissible lift is possible. -/
theorem lift_closed (h : Chains T w) (R : Submodule ℂ V)
    (hk : LinearMap.ker T ≤ span ℂ (Set.range (fun i => w i 0)))
    (hr : block w p ≤ R) (he : Disjoint (edge w p) R)
    {x : V} (hx : x ∈ R) (ht : T x ∈ block w p) : x ∈ block w p := by
  have inc : LinearMap.ker T ≤ block w p ⊔ edge w p := by
    refine hk.trans (span_le.mpr ?_)
    rintro _ ⟨i,rfl⟩
    exact through_edge i (Nat.zero_le _)
  obtain ⟨y,hy,eq⟩ := lifted h p ht
  have z : x-y ∈ LinearMap.ker T := by rw [LinearMap.mem_ker, map_sub, eq, sub_self]
  have q : x ∈ block w p ⊔ edge w p := by
    simpa using (block w p ⊔ edge w p).add_mem (inc z) hy
  obtain ⟨a,ha,b,hb,rfl⟩ := mem_sup.mp q
  have eb : b ∈ R := by simpa using R.sub_mem hx (hr ha)
  rw [disjoint_def.mp he b hb eb, add_zero]
  exact ha

/-- The generalized root space with all iterates required to be admissible. -/
def root (T : Module.End ℂ V) (R : Submodule ℂ V) : Set V :=
  {x | (∀ j : ℕ, (T^j) x ∈ R) ∧ ∃ n : ℕ, (T^n) x = 0}

theorem exhaustion (h : Chains T w) (R : Submodule ℂ V)
    (hk : LinearMap.ker T ≤ span ℂ (Set.range (fun i => w i 0)))
    (hr : block w p ≤ R) (he : Disjoint (edge w p) R) :
    root T R = (block w p : Set V) := by
  ext x
  constructor
  · rintro ⟨hadm,n,hn⟩
    change x ∈ block w p
    induction n generalizing x with
    | zero =>
      have : x = 0 := by simpa using hn
      rw [this]
      exact zero_mem _
    | succ n ih =>
      apply lift_closed h R hk hr he (by simpa using hadm 0)
      apply ih
      · intro j
        simpa only [pow_succ, mul_apply_eq_comp] using hadm (j+1)
      · rwa [pow_succ, mul_apply_eq_comp] at hn
  · intro hx
    change x ∈ block w p at hx
    unfold block at hx
    induction hx using Submodule.span_induction with
    | mem x hx =>
      obtain ⟨⟨i,j⟩,rfl⟩ := hx
      change w i j.val ∈ root T R
      refine ⟨?_, j.val+1, above_height h i (Nat.lt_succ_self _)⟩
      intro n
      generalize hv : j.val = k
      have lk : k < p i := hv ▸ j.isLt
      clear hv
      induction n generalizing k with
      | zero =>
        rw [pow_zero, one_apply_eq_self]
        exact hr (subset_span ⟨⟨i,k,lk⟩,rfl⟩)
      | succ n ih =>
        rw [pow_succ, mul_apply_eq_comp]
        cases k with
        | zero => rw [h.head, map_zero]; exact zero_mem _
        | succ k => rw [h.step]; exact ih k (by omega)
    | zero => exact ⟨fun j => by simp, 0, by simp⟩
    | add x y _ _ hx hy =>
      obtain ⟨a,m,em⟩ := hx
      obtain ⟨b,n,en⟩ := hy
      refine ⟨fun j => by rw [map_add]; exact R.add_mem (a j) (b j), m+n, ?_⟩
      rw [map_add, pow_add, mul_apply_eq_comp _ _ y, en, map_zero, add_zero,
        ← pow_add, Nat.add_comm, pow_add, mul_apply_eq_comp, em, map_zero]
    | smul c x _ hx =>
      obtain ⟨a,m,em⟩ := hx
      refine ⟨fun j => by rw [map_smul]; exact R.smul_mem _ (a j), m, ?_⟩
      rw [map_smul, em, smul_zero]

end Toda.Jordan
