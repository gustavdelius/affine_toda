module

public import TodaProof.WavesBridge
public import Mathlib.Algebra.BigOperators.Option
public import Mathlib.Order.WithBot

/-! Split the N+1 soliton sum according to the presence of the extra wave. -/
@[expose] public section
noncomputable section
namespace Toda.Probe
open Complex Toda.Classical Toda.Hirota Finset Function
variable {N : Type*} {h : ℕ} [NeZero h]

def front {A : Type*} (b : A) (a : N → A) : Option N → A
  | none => b
  | some i => a i

private def split [DecidableEq N] : Finset (Option N) ≃ Bool × Finset N where
  toFun s := (decide (none ∈ s), eraseNone s)
  invFun p := if p.1 then insertNone p.2 else p.2.map Embedding.some
  left_inv s := by
    by_cases hs : none ∈ s
    · simp [hs, insert_eq_of_mem]
    · simp [hs, erase_eq_of_notMem]
  right_inv := by rintro ⟨(_|_),s⟩ <;> simp

theorem subsets [DecidableEq N] [Fintype N] (f : Finset (Option N) → ℂ) :
    ∑ S, f S = (∑ s : Finset N, f (s.map Embedding.some)) + ∑ s, f (insertNone s) := by
  rw [← (split (N := N)).symm.sum_comp f, Fintype.sum_prod_type, Fintype.sum_bool, add_comm]
  rfl

variable [LinearOrder N]
attribute [-instance] instLTOption
local instance opt : LinearOrder (Option N) := inferInstanceAs (LinearOrder (WithBot N))

private theorem before (i : N) : (none : Option N) < some i := WithBot.bot_lt_coe i
private theorem after (i : N) : ¬ (some i : Option N) < none := not_lt_bot (α := WithBot N)
private theorem compare_some (i j : N) : some i < some j ↔ i < j :=
  WithBot.coe_lt_coe

def static (m : ℝ) (a : N → ZMod h) (ξ : N → ℂ) (w : N → ℂ) (j : ZMod h) (x : ℝ) :=
  fun s : Finset N => interactions a 0 s *
    ∏ i ∈ s, (wave (a i) j * pulse (a i) m 0 (ξ i) x 0) * w i

variable (m : ℝ) (a : N → ZMod h) (ξ : N → ℂ) (b : ZMod h) (θ : ℂ)
def X (a : N → ZMod h) (b : ZMod h) (θ : ℂ) (i : N) := interaction b (a i) θ

private theorem omit_wave (j : ZMod h) (x t : ℝ) (η : ℂ) (s : Finset N) :
    coeffs m (front b a) (front θ 0) (front η ξ) x t j (s.map Embedding.some) =
      static m a ξ 1 j x s := by
  simp [coeffs, static, interactions, prod_filter, front, compare_some, pulse]

private theorem with_wave (j : ZMod h) (x t : ℝ) (η : ℂ) (s : Finset N) :
    coeffs m (front b a) (front θ 0) (front η ξ) x t j (insertNone s) =
      wave b j * pulse b m θ η x t * static m a ξ (X a b θ) j x s := by
  simp [coeffs, static, interactions, prod_filter, front, X, compare_some, before, after,
    prod_mul_distrib, pulse]
  ring

variable [Fintype N]

def background (j : ZMod h) (x : ℝ) := ∑ s, static m a ξ 1 j x s
def signal (j : ZMod h) (x : ℝ) :=
  wave b j * pulse b m θ 0 x 0 * ∑ s, static m a ξ (X a b θ) j x s

theorem separate (j : ZMod h) (x t : ℝ) (η : ℂ) :
    tauN m (front b a) (front θ 0) (front η ξ) x t j =
      background m a ξ j x + (exp η * signal m a ξ b θ j x) *
        exp (-(particleMass m b : ℂ) * sinh θ * t) := by
  simp only [tauN, row, Pi.one_apply, mul_one, subsets, omit_wave, with_wave,
    ← Finset.mul_sum, background, signal]
  have e : pulse b m θ η x t = pulse b m θ 0 x 0 * exp η *
      exp (-(particleMass m b : ℂ) * sinh θ * t) := by
    simp only [pulse, ← exp_add, ofReal_zero]
    congr 1
    ring
  rw [e]
  ring

theorem at_rest (j : ZMod h) (x t : ℝ) :
    tauN m a 0 ξ x t j = background m a ξ j x := by
  simp [tauN, row, background, static, coeffs, pulse]

def Clear (a : N → ZMod h) (b : ZMod h) (θ : ℂ) : Prop :=
  ∀ i, cosh θ - cos ((angle b : ℂ) + angle (a i)) ≠ 0

omit [Fintype N] [NeZero h] in
theorem regular (reg : Toda.Waves.Regular a 0) (cl : Clear a b θ) :
    Toda.Waves.Regular (front b a) (front θ 0) := by
  rintro (_|i) (_|j) lt
  · exact (lt_irrefl _ lt).elim
  · simpa [front] using cl j
  · exact (after i lt).elim
  · exact reg i j ((compare_some i j).mp lt)

end Toda.Probe
