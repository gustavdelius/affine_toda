module

public import TodaChannel.Net

/-! X1 and X2 with all channel zeros and poles in the normalized real interval.
Taking orders after reduction allows cancellations within a mass level. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Complex Filter Topology Toda.Channel

def BoundedRoots (M : ℝ) (X : ℂ → ℂ) :=
  ∀ k : ℂ, meromorphicOrderAt X k ≠ 0 → ∃ w : ℝ, |w| ≤ 1 ∧ k = -I * ↑(M*w)

structure Family (M : ℝ) where
  Index : Type
  finite : Fintype Index
  p : Index → RatFunc ℂ
  bar : Equiv.Perm Index
  reciprocal : ∀ i, ∀ᶠ k in cofinite, reduced (p i) k * reduced (p (bar i)) (-k) = 1
  bounds : ∀ i, BoundedRoots M (reduced (p i))

variable {M : ℝ}

theorem reduced_order_sum {ι : Type} [Fintype ι] (p : ι → RatFunc ℂ) (h : ∀ i, p i ≠ 0)
    (k : ℂ) : meromorphicOrderAt (reduced (∏ i, p i)) k =
      ∑ i, meromorphicOrderAt (reduced (p i)) k := by
  have e : reduced (∏ i, p i) =ᶠ[𝓝[≠] k] fun z => ∏ i, reduced (p i) z :=
    (reduced_product p Finset.univ).filter_mono (nhdsNE_le_cofinite k)
  rw [meromorphicOrderAt_congr e]
  refine meromorphicOrderAt_fun_prod (f := fun i => reduced (p i)) ?_
  intro i _
  obtain ⟨S,n,f⟩ := reduced_factors (h i)
  exact factor_mero f k

theorem channel_nonzero (C : Family M) (i : C.Index) : C.p i ≠ 0 := by
  intro h
  obtain ⟨k,hk⟩ := (C.reciprocal i).exists
  simp [h,reduced] at hk

theorem bounded_product (C : Family M) :
    letI := C.finite
    BoundedRoots M (reduced (∏ i, C.p i)) := by
  let := C.finite
  intro k hk
  rw [reduced_order_sum C.p (channel_nonzero C)] at hk
  by_contra out
  apply hk
  exact Finset.sum_eq_zero fun i _ => by
    by_contra hi
    exact out (C.bounds i k hi)

theorem interval_regular {X : ℂ → ℂ} (h : BoundedRoots M X) (k : ℝ) (hk : k ≠ 0) :
    meromorphicOrderAt X (k : ℂ) = 0 := by
  by_contra v
  obtain ⟨w,_,e⟩ := h k v
  apply hk
  simpa using congrArg Complex.re e

def channels (C : Family M) : Channel.Channels where
  Index := C.Index
  finite := C.finite
  p := C.p
  bar := C.bar
  reciprocal := C.reciprocal
  regular := interval_regular (bounded_product C)

theorem bounded_level (C : Family M) : BoundedRoots M (transmission (channels C)) :=
  bounded_product C

end Toda.Well
