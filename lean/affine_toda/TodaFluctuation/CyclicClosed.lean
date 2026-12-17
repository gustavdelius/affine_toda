module

public import TodaFluctuation.Pair
public import TodaClassical.Degeneracy

/-! Closed channels at the folded threshold. Squaring the dispersion
relation bounds the absolute cosine of the channel angle for both
members of each conjugate pair. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical (wave particleMass particle_positive angle zero_mode)
open Toda.Probe Toda.Pair Toda.Folded Complex
open scoped Real
variable {n a : ℕ} [NeZero (2*n)] {m k : ℝ}

private theorem negative_cos {u v : ℝ} (hu : 0 < Real.sin u) (hv : 0 < Real.sin v)
    (h : Real.cos u ^ 2 < Real.sin v ^ 2) : Real.cos (u+v) < 0 := by
  have p : (Real.cos u * Real.cos v)^2 < (Real.sin u * Real.sin v)^2 := by
    rw [mul_pow, mul_pow, Real.sin_sq u, Real.sin_sq v]
    rw [Real.sin_sq v] at h
    linarith
  rw [sq_lt_sq, abs_of_pos (mul_pos hu hv)] at p
  rw [Real.cos_add, sub_neg]
  exact (le_abs_self _).trans_lt p

theorem closed_pair (ha : 0 < a) (h : a < n) (hm : 0 < m) (b : ZMod (2*n))
    (hk : 0 < k) (disp : k^2 = particleMass m b ^ 2 - mass m n (n-a)^2)
    (t : ℂ) (ht : cosh t = k / (particleMass m b : ℂ)) :
    b ≠ 0 ∧ Clear (pair (a:ZMod (2*n))) b t ∧ k ≤ mass m n a ∧
    (k = mass m n a → ∀ i, X (pair (a:ZMod (2*n))) b t i = 0) := by
  have hn : 0 < n := by omega
  have hb : b ≠ 0 := by
    intro e
    rw [e, zero_mode] at disp
    nlinarith [sq_nonneg (mass m n (n-a))]
  have na : (a:ZMod (2*n)) ≠ 0 := by
    rw [← ZMod.val_pos, ZMod.val_natCast_of_lt (by omega)]
    exact ha
  have s (i) : Real.sin (angle (pair (a:ZMod (2*n)) i)) = Real.sin (theta n a) := by
    cases i
    · rw [pair, Toda.Folded.physical h.le]
    · rw [pair, opposite _ na, Real.sin_pi_sub, Toda.Folded.physical h.le]
  have sa : 0 < Real.sin (theta n a) := Real.sin_pos_of_pos_of_lt_pi (bounds ha h).1
    (by linarith [(bounds ha h).2, Real.pi_pos])
  have sb : 0 < Real.sin (angle b) := by
    have t := particle_positive hb hm
    exact pos_of_mul_pos_right t (by positivity : 0 ≤ 2*m)
  have r : k^2 + (2*m)^2 * Real.cos (angle b)^2 = mass m n a ^ 2 := by
    rw [disp, ← (Toda.Folded.threshold h m).2, mass, half hn,
      Real.sin_pi_div_two, mul_one, particleMass, mul_pow]
    linear_combination (2*m)^2 * Real.sin_sq_add_cos_sq (angle b)
  have p : 0 < mass m n a := mul_pos (by positivity) sa
  have lt : Real.cos (angle b)^2 < Real.sin (theta n a)^2 := by
    rw [mass, mul_pow (2*m)] at r
    exact lt_of_mul_lt_mul_left (by linarith [sq_pos_of_pos hk] :
      (2*m)^2 * Real.cos (angle b)^2 < (2*m)^2 * Real.sin (theta n a)^2) (sq_nonneg _)
  refine ⟨hb,?_,?_,?_⟩
  · intro i
    have q := negative_cos sb (show 0 < Real.sin (angle (pair (a:ZMod (2*n)) i)) by rw [s]; exact sa)
      (by rw [s]; exact lt)
    rw [ht, ← ofReal_div, ← ofReal_add, ← ofReal_cos, ← ofReal_sub, ofReal_ne_zero]
    exact (sub_pos.mpr (q.trans (div_pos hk (particle_positive hb hm)))).ne'
  · nlinarith [mul_nonneg (sq_nonneg (2*m)) (sq_nonneg (Real.cos (angle b)))]
  · intro e i
    have c : Real.cos (angle b) = 0 := by
      have v : (2*m)^2 * Real.cos (angle b)^2 = 0 := by rw [e] at r; linarith
      exact sq_eq_zero_iff.mp ((mul_eq_zero.mp v).resolve_left (by positivity))
    have y : Real.sin (angle b) = 1 := by
      have t := Real.sin_sq_add_cos_sq (angle b)
      rw [c] at t
      nlinarith
    rw [X, Toda.Hirota.interaction, ht, e, particleMass, y, mul_one, mass,
      ← ofReal_sub, ← ofReal_cos, Real.cos_sub, c, y, zero_mul, one_mul, zero_add, s,
      ofReal_mul, mul_div_cancel_left₀ _ (ofReal_ne_zero.mpr (by positivity)), sub_self, zero_div]

end Toda.Cyclic
