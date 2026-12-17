import Cylinder
import Newton

open Matrix Finset Toda.Newton
open scoped RealInnerProductSpace
noncomputable section
set_option autoImplicit false

namespace Toda.Cylinder
variable {T W : ℕ}

/-- A row of the gradient either joins two neighbours or meets a wall. -/
theorem edge_type (d : Site T W → Site T W → ℝ) (a : ℝ)
    (ht : ∀ t i, d (t+1,i) (t,i) ≤ a)
    (hx : ∀ t (i : Fin W), d (t,i.succ) (t,i.castSucc) ≤ a)
    (e : Edge T W) :
    (∃ i, gradient T W e = Pi.single i 1) ∨
    ∃ i j, d i j ≤ a ∧ gradient T W e = Pi.single i 1 - Pi.single j 1 := by
  rcases e with ⟨t,i⟩ | (⟨t,i⟩ | t)
  · exact Or.inr ⟨_,_,ht t i,rfl⟩
  · cases i using Fin.cases with
    | zero => exact Or.inl ⟨(t,0),rfl⟩
    | succ i => exact Or.inr ⟨_,_,hx t i,rfl⟩
  · exact Or.inl ⟨(t,Fin.last W),rfl⟩

theorem network (T W : ℕ) : Network (laplacian T W) := by
  have he := edge_type (T := T) (W := W) (fun _ _ => 0) 0 (fun _ _ => le_rfl) (fun _ _ => le_rfl)
  refine ⟨laplacian_pos T W, ?_, ?_⟩
  · intro x y h
    unfold laplacian
    rw [Matrix.mul_apply]
    apply sum_nonpos
    intro e _
    rw [transpose_apply]
    rcases he e with ⟨i,hi⟩ | ⟨i,j,_,hij⟩
    · rw [hi]; simp [Pi.single_apply]; split_ifs <;> grind
    · rw [hij]
      simp only [Pi.sub_apply, Pi.single_apply]
      split_ifs <;> grind
  · intro x
    simp only [laplacian, Matrix.mul_apply, transpose_apply]
    rw [sum_comm]
    apply sum_nonneg
    intro e _
    rw [← Finset.mul_sum]
    rcases he e with ⟨i,hi⟩ | ⟨i,j,_,hij⟩
    · rw [hi]; simp [Pi.single_apply]; split <;> norm_num
    · rw [hij]
      simp [Pi.single_apply, sum_sub_distrib]

theorem locality (d : Site T W → Site T W → ℝ) (a : ℝ)
    (hs : ∀ x y, d x y = d y x)
    (ht : ∀ t i, d (t+1,i) (t,i) ≤ a)
    (hx : ∀ t (i : Fin W), d (t,i.succ) (t,i.castSucc) ≤ a)
    (x y : Site T W) (hne : x ≠ y) (hxy : a < d x y) : laplacian T W x y = 0 := by
  rw [laplacian, Matrix.mul_apply]
  apply sum_eq_zero
  intro e _
  rw [transpose_apply]
  rcases edge_type d a ht hx e with ⟨i,hi⟩ | ⟨i,j,hij,he⟩
  · rw [hi]; simp [Pi.single_apply]; grind
  · rw [he]
    have hyx : a < d y x := by rw [hs]; exact hxy
    simp only [Pi.sub_apply, Pi.single_apply]
    split_ifs <;> grind

variable {I R : Type} [Fintype I] [DecidableEq I] [Fintype R]

def balls (d : Site T W → Site T W → ℝ) (a : ℝ) (s : I → Site T W) (δ : I → ℝ) (i : I) :=
  univ.filter fun y => d (s i) y ≤ (δ i - a) / 2 - a / 8

/-- Valid for any metric with bond lengths at most a and any upper cap
on the nearest-neighbour radii. Empty balls are permitted. -/
theorem lattice_newton (d : Site T W → Site T W → ℝ) {a : ℝ} (ha : 0 < a)
    (hd : ∀ x, d x x = 0) (hs : ∀ x y, d x y = d y x)
    (tri : ∀ x y z, d x z ≤ d x y + d y z)
    (ht : ∀ t i, d (t+1,i) (t,i) ≤ a)
    (hx : ∀ t (i : Fin W), d (t,i.succ) (t,i.castSucc) ≤ a)
    (s : I → Site T W) (δ : I → ℝ) (hδ : ∀ i j, i ≠ j → δ i ≤ d (s i) (s j))
    (q : I → EuclideanSpace ℝ R) :
    let B := balls d a s δ
    let p := fun i => mu (laplacian T W) (B i) (s i)
    let E := fun i => spread (green T W) (p i) (p i)
    (-(∑ i, ‖q i‖ ^ 2 * E i) ≤
      ∑ i, ∑ j ∈ univ.erase i, ⟪q i, q j⟫ * green T W (s i) (s j)) ∧
    ∀ i, E i ≤ green T W (s i) (s i) ∧
      ∀ K : ℝ, 0 ≤ K → (∀ y ∉ B i, green T W (s i) y ≤ K) → E i ≤ K := by
  intro B p E
  refine ⟨newton (network T W) s B q ?_ ?_, fun i => self_bounds (network T W) (B i) (s i)⟩
  · intro i j h hi
    have hu := (mem_filter.mp hi).2
    have ht' := tri (s j) (s i) (s j)
    rw [hd, hs (s i) (s j)] at ht'
    linarith [hδ j i h.symm]
  · intro i j h x hx' y hy'
    have hu := (mem_filter.mp hx').2
    have hv := (mem_filter.mp hy').2
    have ht' := tri x y (s j)
    rw [hs y (s j)] at ht'
    have hj := hδ j i h.symm
    rw [hs (s j) (s i)] at hj
    have hg : a < d x y := by linarith [hδ i j h, tri (s i) x (s j)]
    exact locality d a hs ht hx x y (fun he => by rw [he, hd] at hg; linarith) hg

end Toda.Cylinder
