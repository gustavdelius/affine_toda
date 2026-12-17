module

public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.LinearAlgebra.Pi
public import Mathlib.Algebra.Module.BigOperators
public import Mathlib.Data.ZMod.Basic
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.NormNum

@[expose] public section

/-! Projected affine roots, the physical hyperplane and the mass matrix. -/
open Matrix
noncomputable section
namespace Toda.Classical

variable {K : Type*} [Field K] {h : ℕ} [NeZero h]

def mass {J D : Type*} [Fintype J] (α : J → D → K) (n : J → K) (m : K) :
    Matrix D D K :=
  Matrix.of fun i k => m^2 * ∑ j, n j * (α j i * α j k)

theorem mass_trace {J D : Type*} [Fintype J] [Fintype D] (α : J → D → K) (n : J → K) (m : K) :
    (mass α n m).trace = m^2 * ∑ j, n j * (α j ⬝ᵥ α j) := by
  simp only [Matrix.trace, Matrix.diag_apply, mass, Matrix.of_apply, dotProduct,
    ← Finset.mul_sum]
  rw [Finset.sum_comm]
  simp only [Finset.mul_sum]

theorem mass_apply {J D : Type*} [Fintype J] [Fintype D] (α : J → D → K) (n : J → K)
    (m : K) (x : D → K) (i : D) :
    (mass α n m *ᵥ x) i = m^2 * ∑ j, n j * α j i * (α j ⬝ᵥ x) := by
  simp only [Matrix.mulVec, dotProduct, mass, Matrix.of_apply, Finset.sum_mul, Finset.mul_sum,
    mul_assoc]
  rw [Finset.sum_comm]

def root (j : ZMod h) : ZMod h → K := Pi.single j 1 - Pi.single (j+1) 1

def plane (K : Type*) [Field K] (h : ℕ) [NeZero h] : Submodule K (ZMod h → K) where
  carrier := {x | ∑ i, x i = 0}
  zero_mem' := by simp
  add_mem' {x y} hx hy := by
    change ∑ i, x i = 0 at hx
    change ∑ i, y i = 0 at hy
    simp [Finset.sum_add_distrib, hx, hy]
  smul_mem' c x hx := by
    change ∑ i, x i = 0 at hx
    simp [← Finset.mul_sum, hx]

theorem root_mem (j : ZMod h) : root j ∈ plane K h := by
  change ∑ i, (root j i : K) = 0
  simp [root, Finset.sum_sub_distrib, Pi.single_apply]

theorem balance (K : Type*) [Field K] (h : ℕ) [NeZero h] :
    ∑ j : ZMod h, (root j : ZMod h → K) = 0 := by
  unfold root
  rw [Finset.sum_sub_distrib, sub_eq_zero]
  exact (Equiv.sum_comp (Equiv.addRight (1 : ZMod h)) (fun i => (Pi.single i (1:K)))).symm

theorem span_roots (K : Type*) [Field K] (h : ℕ) [NeZero h] :
    Submodule.span K (Set.range (root (h := h) (K := K))) = plane K h := by
  refine le_antisymm (Submodule.span_le.mpr ?_) ?_
  · rintro _ ⟨j, rfl⟩
    exact root_mem j
  let P := Submodule.span K (Set.range (root (h := h) (K := K)))
  have telescopes (n : ℕ) :
      Pi.single (n : ZMod h) (1:K) - Pi.single 0 1 ∈ P := by
    induction n with
    | zero => simp
    | succ n ih =>
      have r : root (n : ZMod h) ∈ P := Submodule.subset_span ⟨_,rfl⟩
      simp only [root] at r
      rw [Nat.cast_succ]
      simpa using P.sub_mem ih r
  intro x hx
  change ∑ i, x i = 0 at hx
  have t : (∑ i, x i • (Pi.single i (1:K) - Pi.single (0 : ZMod h) 1)) ∈ P := by
    refine P.sum_mem fun i _ => P.smul_mem _ ?_
    simpa only [ZMod.natCast_zmod_val] using telescopes i.val
  simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hx, zero_smul, sub_zero] at t
  have e : ∑ i, x i • Pi.single i (1:K) = x := by
    funext i
    simp [Finset.sum_apply, Pi.single_apply]
  rwa [e] at t

theorem root_dot (j : ZMod h) (x : ZMod h → K) : root j ⬝ᵥ x = x j - x (j+1) := by
  simp [root, sub_dotProduct, single_dotProduct]

/-- The two off-diagonal contributions coincide when h = 2. -/
theorem cartan (j k : ZMod h) :
    (root j : ZMod h → K) ⬝ᵥ root k =
      (if j = k then 2 else 0) - (if j = k+1 then 1 else 0) - (if j+1 = k then 1 else 0) := by
  rw [root_dot]
  simp only [root, Pi.sub_apply, Pi.single_apply, add_left_inj]
  split_ifs <;> ring

theorem length_sq (j : ZMod h) (hh : 2 ≤ h) : (root j : ZMod h → K) ⬝ᵥ root j = 2 := by
  let _ : Fact (1 < h) := ⟨hh⟩
  rw [cartan]
  simp

theorem mass_cycle (m : K) (x : ZMod h → K) (i : ZMod h) :
    (mass root (fun _ => 1) m *ᵥ x) i = m^2 * (2*x i - x (i+1) - x (i-1)) := by
  have e (j : ZMod h) : i = j+1 ↔ i-1 = j := (sub_eq_iff_eq_add).symm
  rw [mass_apply]
  simp only [↓root_dot, one_mul, root, Pi.sub_apply, Pi.single_apply, e, sub_mul,
    Finset.sum_sub_distrib, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true,
    sub_add_cancel]
  ring

end Toda.Classical
