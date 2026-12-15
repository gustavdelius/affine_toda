module

public import TodaFluctuation.CyclicField

/-! An explicit nonsingular phase works in every rank. Its h-th power
is imaginary, while the h-th power of a vanishing-tau term is real. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Matrix Toda.Classical Complex ZMod AddChar
open scoped Real
variable {h : ℕ} [NeZero h] (m : ℝ) (a : ZMod h)

def phase (h : ℕ) := (π / 2 * I) / (h:ℂ)

theorem regular (j : ZMod h) (x : ℝ) : tau a j m 0 (phase h) x 0 ≠ 0 := by
  have hh : (h:ℂ) ≠ 0 := by exact_mod_cast NeZero.ne h
  have w : wave a j ^ h = 1 := by
    rw [wave, ← map_nsmul_eq_pow, nsmul_eq_mul, ZMod.natCast_self, zero_mul, map_zero_eq_one]
  have p : exp (phase h)^h = I := by
    rw [phase, ← Complex.exp_nat_mul, mul_div_cancel₀ _ hh, exp_pi_div_two_mul_I]
  let r := Real.exp (particleMass m a*x)
  have t : pulse a m 0 (phase h) x 0 = (r:ℂ) * exp (phase h) := by
    simp [pulse, r, Complex.exp_add]
  intro e
  rw [tau, t, add_comm, ← eq_neg_iff_add_eq_zero] at e
  have v := congrArg (fun z : ℂ => z^h) e
  simp only [mul_pow, w, p, one_mul] at v
  rw [← ofReal_one, ← ofReal_neg, ← ofReal_pow, ← ofReal_pow] at v
  have q := congrArg Complex.im v
  rw [mul_I_im, ofReal_re, ofReal_im] at q
  exact pow_ne_zero _ (Real.exp_pos _).ne' q

theorem channel_eigenvector :
    mass root (fun _ => 1) (m:ℂ) *ᵥ channel a = (particleMass m a : ℂ)^2 • channel a := by
  have e : channel a = (1 - (stdAddChar a)⁻¹) • wave a := by
    funext j
    simp only [channel, wave, sub_eq_add_neg, mul_add, mul_neg, mul_one, map_add_eq_mul,
      map_neg_eq_inv, Pi.smul_apply, smul_eq_mul]
    ring
  rw [e, Matrix.mulVec_smul, mass_eigenvector, smul_comm]

end Toda.Cyclic
