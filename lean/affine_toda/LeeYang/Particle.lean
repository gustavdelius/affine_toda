module

public import LeeYang.Blocks
public import Mathlib.Tactic.Positivity

@[expose] public section

/-! Part IV. Rescale the Lee–Yang block to Coxeter number h.
The book's step-two sequence is represented recursively by chain. -/
open Complex Filter Topology
open scoped Real
noncomputable section
namespace Toda.LeeYang

namespace Particle

def coupling (β : ℝ) := 1/(2*π) * β^2 / (1 + β^2/(4*π))

theorem coupling_dual (β : ℝ) (hβ : 0 < β) : coupling (4*π/β) = 2 - coupling β := by
  unfold coupling
  field_simp
  ring

def block (h x z : ℂ) := B (6*x/h) z

theorem block_formula (h x z : ℂ) :
    block h x z = sinh (z/2 + I*π*x/(2*h)) / sinh (z/2 - I*π*x/(2*h)) := by
  unfold block B d
  ring_nf

def brace (h c x z : ℂ) :=
  block h (x-1) z * block h (x+1) z / (block h (x-1+c) z * block h (x+1-c) z)

theorem brace_dual (h c x z : ℂ) : brace h (2-c) x z = brace h c x z := by
  unfold brace
  rw [show x-1+(2-c) = x+1-c by ring, show x+1-(2-c) = x-1+c by ring, mul_comm (block h (x+1-c) z)]

theorem brace_neg (h c x z : ℂ) : brace h c (-x) z = (brace h c x z)⁻¹ := by
  have e (y : ℂ) : block h (-y) z = (block h y z)⁻¹ := by
    unfold block
    rw [show 6*(-y)/h = -(6*y/h) by ring, param_neg]
  unfold brace
  rw [show -x-1 = -(x+1) by ring, show -x+1 = -(x-1) by ring,
      show -(x+1)+c = -(x+1-c) by ring, show -(x-1)-c = -(x-1+c) by ring]
  simp only [e, div_eq_mul_inv, mul_inv, inv_inv]
  ring

theorem brace_crossing (h c x z : ℂ) (hh : h ≠ 0) :
    brace h c x (π*I-z) = brace h c (h-x) z := by
  have e (y : ℂ) : block h y (π*I-z) = -block h (h-y) z := by
    unfold block
    rw [block_crossing, show 6-6*y/h = 6*(h-y)/h by field_simp]
  unfold brace
  simp only [e, neg_mul_neg]
  rw [show h-(x-1) = h-x+1 by ring, show h-(x+1) = h-x-1 by ring,
      show h-(x-1+c) = h-x+1-c by ring, show h-(x+1-c) = h-x-1+c by ring]
  ring

theorem brace_off (h c x p : ℂ) : ∀ᶠ z in 𝓝[≠] p, brace h c x z ≠ 0 := by
  have e (y : ℂ) : ∀ᶠ z in 𝓝[≠] p, block h y z ≠ 0 := block_off _ _
  filter_upwards [e (x-1), e (x+1), e (x-1+c), e (x+1-c)] with z a b f g
  exact div_ne_zero (mul_ne_zero a b) (mul_ne_zero f g)

theorem brace_zero (h c p : ℂ) : ∀ᶠ z in 𝓝[≠] p, brace h c 0 z = 1 := by
  filter_upwards [block_off (6/h) p, block_off (6*(1-c)/h) p] with z a b
  unfold brace block
  rw [show 6*(0-1)/h = -(6/h) by ring, show 6*(0+1)/h = 6/h by ring,
      show 6*(0-1+c)/h = -(6*(1-c)/h) by ring, zero_add, param_neg, param_neg,
      inv_mul_cancel₀ a, inv_mul_cancel₀ b, div_one]

/-- n factors with arguments x, x+2, ..., x+2(n-1). -/
def chain (h c : ℂ) : ℕ → ℂ → ℂ → ℂ
  | 0, _, _ => 1
  | n+1, x, z => brace h c x z * chain h c n (x+2) z

theorem chain_end (h c z : ℂ) (n : ℕ) (x : ℂ) :
    chain h c (n+1) x z = chain h c n x z * brace h c (x+2*n) z := by
  induction n generalizing x with
  | zero => simp [chain]
  | succ n ih =>
    rw [chain, ih, chain, mul_assoc, Nat.cast_succ,
      show x+2+2*n = x+2*((n:ℂ)+1) by ring]

theorem chain_add (h c z : ℂ) (n m : ℕ) (x : ℂ) :
    chain h c (n+m) x z = chain h c n x z * chain h c m (x+2*n) z := by
  induction n generalizing x with
  | zero => simp [chain]
  | succ n ih =>
    rw [Nat.succ_add, chain, ih, chain, mul_assoc, Nat.cast_succ,
      show x+2+2*n = x+2*((n:ℂ)+1) by ring]

theorem chain_symmetric (h c p : ℂ) (n : ℕ) :
    ∀ᶠ z in 𝓝[≠] p, chain h c n (1-n) z = 1 := by
  induction n using Nat.twoStepInduction with
  | zero => simp [chain]
  | one => simpa [chain] using brace_zero h c p
  | more n ih _ =>
    filter_upwards [ih, brace_off h c (n+1) p] with z a b
    rw [chain, chain_end]
    push_cast
    rw [show (1:ℂ)-(n+2)+2 = 1-n by ring,
        show (1:ℂ)-(n+2) = -(n+1:ℂ) by ring,
        show (1:ℂ)-n+2*n = n+1 by ring, brace_neg, a, one_mul, inv_mul_cancel₀ b]

theorem chain_crossing (h c z : ℂ) (hh : h ≠ 0) (n : ℕ) (x : ℂ) :
    chain h c n x (π*I-z) = chain h c n (h-x-2*n+2) z := by
  induction n generalizing x with
  | zero => rfl
  | succ n ih =>
    rw [chain, brace_crossing _ _ _ _ hh, ih, chain_end]
    push_cast
    rw [show h-x-2*(n+1:ℂ)+2 = h-(x+2)-2*n+2 by ring,
        show h-(x+2)-2*n+2+2*n = h-x by ring, mul_comm]

/-- eq-an-smatrix. Its min(a,b) terms run from |a-b|+1 through a+b-1. -/
def amplitude (h c : ℂ) (a b : ℕ) :=
  chain h c (min a b) (((a-b : ℕ) : ℂ) + ((b-a : ℕ) : ℂ) + 1)

theorem padded (h c p : ℂ) (a b : ℕ) :
    ∀ᶠ z in 𝓝[≠] p, amplitude h c a b z = chain h c a ((b:ℂ)-a+1) z := by
  unfold amplitude
  rcases le_total a b with h' | h'
  · simp [min_eq_left h', Nat.sub_eq_zero_of_le h', Nat.cast_sub h']
  · filter_upwards [chain_symmetric h c p (a-b)] with z e
    have k := chain_add h c z (a-b) b (1-((a-b : ℕ) : ℂ))
    rw [Nat.sub_add_cancel h', e, one_mul, Nat.cast_sub h'] at k
    rw [min_eq_right h', Nat.sub_eq_zero_of_le h', Nat.cast_zero, Nat.cast_sub h',
      show (b:ℂ)-a+1 = 1-(a-b:ℂ) by ring, k]
    ring_nf

theorem crossing (h a b : ℕ) (hh : 0 < h) (hb : b ≤ h) (c p : ℂ) :
    ∀ᶠ z in 𝓝[≠] p, amplitude h c a b (π*I-z) = amplitude h c a (h-b) z := by
  have t := ((hasDerivAt_id' p).const_sub (π*I)).tendsto_nhdsNE (by norm_num)
  filter_upwards [t.eventually (padded h c _ a b), padded h c p a (h-b)] with z e f
  rw [e, f, chain_crossing _ _ _ (by exact_mod_cast hh.ne'), Nat.cast_sub hb]
  ring_nf

theorem unitarity (h c p : ℂ) (a b : ℕ) :
    ∀ᶠ z in 𝓝[≠] p, amplitude h c a b z * amplitude h c a b (-z) = 1 := by
  suffices ∀ n x, ∀ᶠ z in 𝓝[≠] p, chain h c n x z * chain h c n x (-z) = 1 from this _ _
  intro n x
  induction n generalizing x with
  | zero => simp [chain]
  | succ n ih =>
    filter_upwards [ih (x+2), brace_off h c x p] with z k e
    have g : brace h c x (-z) = (brace h c x z)⁻¹ := by
      simp only [brace, block, rapidity_neg, div_eq_mul_inv, mul_inv, inv_inv]
    rw [chain, chain, g, mul_mul_mul_comm, k, mul_inv_cancel₀ e, mul_one]

theorem duality (h z : ℂ) (a b : ℕ) (β : ℝ) (hβ : 0 < β) :
    amplitude h (coupling (4*π/β)) a b z = amplitude h (coupling β) a b z := by
  rw [coupling_dual β hβ]
  push_cast
  suffices ∀ n x, chain h (2-coupling β) n x z = chain h (coupling β) n x z from this _ _
  intro n x
  induction n generalizing x with
  | zero => rfl
  | succ n ih => rw [chain, chain, brace_dual, ih]

end Particle
end Toda.LeeYang
