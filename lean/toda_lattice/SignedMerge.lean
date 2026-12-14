import Contraction

open Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {I : Type} [DecidableEq I] {s : Finset I} {i j : I} {a w : I → I → ℝ}
    {t K c M : ℝ}

def padded (w : I → I → ℝ) (M : ℝ) (k l : I) := if k = l then M else w k l

def energy (s : Finset I) (a w : I → I → ℝ) (M : ℝ) :=
  rect s (fun k l => a k l * padded w M k l)

theorem energy_contract (a w : I → I → ℝ) (t M : ℝ) (hi : i ∈ s) (hj : j ∉ s) :
    energy s (contract a i j t) w M + t*M =
    rect (insert j s) (fun k l => a k l * padded w M (redirect i j k) (redirect i j l)) := by
  rw [← contract_total _ (t*M) hi hj]
  apply congrArg (fun x : ℝ => x + t*M)
  apply sum_congr rfl
  intro k hk
  apply sum_congr rfl
  intro l hl
  have hn : i ≠ j := by rintro rfl; contradiction
  have hk' : k ≠ j := by rintro rfl; contradiction
  have hl' : l ≠ j := by rintro rfl; contradiction
  simp only [contract, redirect, ite_eq_right hk', ite_eq_right hl', ite_true]
  split_ifs <;> subst_vars <;> simp [padded,add_mul,sub_mul] <;> split_ifs <;> ring

theorem energy_anti (h : Budget s a t) (w : I → I → ℝ) {B : ℝ} (hm : M ≤ B) :
    energy s a w B ≤ energy s a w M := by
  apply sum_le_sum
  intro k hk
  apply sum_le_sum
  intro l _
  by_cases he : k = l
  · subst l
    have hh := h {k} (singleton_subset_iff.mpr hk) (singleton_nonempty _)
    simp [rect] at hh
    simpa only [padded,ite_true] using mul_le_mul_of_nonpos_left hm hh
  simp [padded,he]

structure Similarity (s : Finset I) (w : I → I → ℝ) (c M : ℝ) : Prop where
  sym : ∀ k l, w k l = w l k
  pos : ∀ k ∈ s, ∀ l ∈ s, k ≠ l → 0 ≤ w k l
  cap : ∀ k ∈ s, ∀ l ∈ s, k ≠ l → w k l ≤ M
  tri : ∀ k ∈ s, ∀ l ∈ s, ∀ u ∈ s, k ≠ l → l ≠ u → k ≠ u →
    min (w k l) (w l u) ≤ w k u + c

omit [DecidableEq I] in
theorem touch (h : Similarity s w c M) (hi : i ∈ s) (hj : j ∈ s)
    (hne : i ≠ j) (he : w i j = M) {k : I} (hk : k ∈ s) (hk1 : k ≠ i) (hk2 : k ≠ j) :
    |w j k - w i k| ≤ c := by
  have h1 := h.tri i hi j hj k hk hne hk2.symm hk1.symm
  have h2 := h.tri j hj i hi k hk hne.symm hk1.symm hk2.symm
  rw [he,min_eq_right (h.cap j hj k hk hk2.symm)] at h1
  rw [h.sym j i,he,min_eq_right (h.cap i hi k hk hk1.symm)] at h2
  rw [abs_le]
  constructor <;> linarith

theorem redirect_error (h : Similarity s w c M) (hi : i ∈ s) (hj : j ∈ s)
    (hne : i ≠ j) (he : w i j = M) (hc : 0 ≤ c) (k : I) (hk : k ∈ s) (l : I) (hl : l ∈ s) :
    |padded w M k l - padded w M (redirect i j k) (redirect i j l)| ≤ c := by
  by_cases h1 : k = j
  · subst k
    by_cases h2 : l = j
    · subst l; simp [padded,hc]
    by_cases h3 : l = i
    · subst l; simp [padded,redirect,hne,hne.symm,h.sym j i,he,hc]
    have hh := touch h hi hj hne he hl h3 h2
    simp only [redirect,padded,ite_true,ite_eq_right h2,ite_eq_right (Ne.symm h2),ite_eq_right (Ne.symm h3)]
    exact hh
  by_cases h2 : l = j
  · subst l
    by_cases h3 : k = i
    · subst k; simp [padded,redirect,hne,he,hc]
    simp only [redirect, padded,ite_true,ite_eq_right h1,ite_eq_right h3]
    rw [h.sym k j,h.sym k i]
    exact touch h hi hj hne he hk h3 h1
  simp [redirect,h1,h2,hc]

end Toda.Cluster
