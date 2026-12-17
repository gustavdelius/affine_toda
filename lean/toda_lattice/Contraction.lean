import UnitMajorant
import NthNeighbour

open Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {I : Type} [DecidableEq I] {s : Finset I} {i j : I}

def rect (s : Finset I) (a : I → I → ℝ) := ∑ k ∈ s, ∑ l ∈ s, a k l

def redirect (i j k : I) := if k = j then i else k

def contract (a : I → I → ℝ) (i j : I) (t : ℝ) (k l : I) :=
  a k l + (if k = i then a j l else 0) + (if l = i then a k j else 0) +
    (if k = i then if l = i then a j j - t else 0 else 0)

omit [DecidableEq I] in
theorem rect_add (s : Finset I) (a b : I → I → ℝ) :
    rect s (fun i j => a i j + b i j) = rect s a + rect s b := by
  simp only [rect,sum_add_distrib]

theorem contract_total (a : I → I → ℝ) (t : ℝ) (hi : i ∈ s) (hj : j ∉ s) :
    rect s (contract a i j t) + t = rect (insert j s) a := by
  unfold contract rect
  simp only [sum_insert hj,sum_add_distrib]
  simp only [← ite_sum_zero, sum_ite_eq', ite_true, hi]
  ring

theorem contract_away (a : I → I → ℝ) (t : ℝ) (hi : i ∉ s) (j : I) :
    rect s (contract a i j t) = rect s a := by
  apply sum_congr rfl
  intro k hk
  apply sum_congr rfl
  intro l hl
  simp [contract,show k ≠ i by rintro rfl; contradiction,show l ≠ i by rintro rfl; contradiction]

def Budget (s : Finset I) (a : I → I → ℝ) (t : ℝ) :=
  ∀ u ⊆ s, u.Nonempty → rect u a ≤ t * ((u.card:ℝ)-1)

theorem budget_contract {a : I → I → ℝ} {t : ℝ} (h : Budget (insert j s) a t)
    (hj : j ∉ s) (i : I) : Budget s (contract a i j t) t := by
  intro u hu hn
  by_cases hi : i ∈ u
  · have he := h (insert j u) (insert_subset_insert j hu) (insert_nonempty _ _)
    have hx : j ∉ u := fun hj' => hj (hu hj')
    rw [← contract_total a t hi hx,card_insert_of_notMem hx,Nat.cast_succ] at he
    linarith
  rw [contract_away _ _ hi]
  exact h u (hu.trans (subset_insert _ _)) hn

theorem contract_abs {a : I → I → ℝ} {t K : ℝ} (ht : 0 ≤ t)
    (ha : ∀ k ∈ insert j s, ∀ l ∈ insert j s, |a k l| ≤ K) (i : I) :
    ∀ k ∈ s, ∀ l ∈ s, |contract a i j t k l| ≤ 4*K+t := by
  intro k hk l hl
  have hk' : k ∈ insert j s := mem_insert_of_mem hk
  have hl' : l ∈ insert j s := mem_insert_of_mem hl
  have hj := mem_insert_self j s
  have h1 := abs_le.mp (ha k hk' l hl')
  have h2 := abs_le.mp (ha j hj l hl')
  have h3 := abs_le.mp (ha k hk' j hj)
  have h4 := abs_le.mp (ha j hj j hj)
  rw [contract, abs_le]
  split_ifs <;> constructor <;> linarith

end Toda.Cluster
