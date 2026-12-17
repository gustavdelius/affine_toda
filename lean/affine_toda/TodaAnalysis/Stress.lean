module

public import TodaSpectral.ThetaPulse

/-! On a regular piece of a characteristic, the other light-cone derivative
of the stress vanishes. The equations use rates a=p+q, b=p−q or their swap. -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
variable {h : ℕ} [NeZero h]

def stress (T U V : ZMod h → ℂ) :=
  ∑ j, (V j / T j - (U j / T j) * (U (j+1) / T (j+1)))

def bilinear (m : ℂ) (T U B C : ZMod h → ℂ) : Prop :=
  ∀ j, T j * C j - U j * B j = m^2 * (T j^2 - T (j-1)*T (j+1))

def linearized (m : ℂ) (T U V B D : ZMod h → ℂ) : Prop :=
  ∀ j, T j * D j - V j * B j =
    m^2 * (2*T j*U j - U (j-1)*T (j+1) - T (j-1)*U (j+1))

omit [NeZero h] in
/-- Along a, the raw derivatives of T, U, B, C are U, V, C, D. -/
theorem differentiate (m : ℂ) (T U B C : ℝ → ZMod h → ℂ) (V D : ZMod h → ℂ) (x : ℝ)
    (t : ∀ j, HasDerivAt (fun y => T y j) (U x j) x)
    (u : ∀ j, HasDerivAt (fun y => U y j) (V j) x)
    (b : ∀ j, HasDerivAt (fun y => B y j) (C x j) x)
    (c : ∀ j, HasDerivAt (fun y => C y j) (D j) x)
    (e : ∀ y, bilinear m (T y) (U y) (B y) (C y)) :
    linearized m (T x) (U x) V (B x) D := by
  intro j
  have lhs := ((t j).mul (c j)).sub ((u j).mul (b j))
  have rhs := (((t j).mul (t j)).sub ((t (j-1)).mul (t (j+1)))).const_mul (m^2)
  have eq := lhs.unique (rhs.congr_of_eventuallyEq (Filter.Eventually.of_forall
    (fun y => by simpa only [pow_two, Pi.sub_apply, Pi.mul_apply] using e y j)))
  linear_combination eq

private theorem balance {m t u v b c d l r s z : ℂ} (ht : t ≠ 0) (hl : l ≠ 0) (hr : r ≠ 0)
    (e : t*c - u*b = m^2 * (t^2 - l*r)) (f : t*d - v*b = m^2 * (2*t*u - s*r - l*z)) :
    (d*t-v*b)/t^2 = m^2 * (2*(u/t) - s/l - z/r) + ((c*t-u*b)/t^2)*(s/l + z/r) := by
  rw [mul_comm d, mul_comm c, e, f]
  field_simp
  ring

/-- Along b, the raw derivatives of T, U, V are B, C, D. Each summand
of the stress has derivative equal to a cyclic difference of fluxes. -/
theorem stress_deriv (m : ℂ) (T U V : ℝ → ZMod h → ℂ) (B C D : ZMod h → ℂ) (x : ℝ)
    (t : ∀ j, HasDerivAt (fun y => T y j) (B j) x)
    (u : ∀ j, HasDerivAt (fun y => U y j) (C j) x)
    (v : ∀ j, HasDerivAt (fun y => V y j) (D j) x)
    (reg : ∀ j, T x j ≠ 0)
    (e : bilinear m (T x) (U x) B C) (f : linearized m (T x) (U x) (V x) B D) :
    HasDerivAt (fun y => stress (T y) (U y) (V y)) 0 x := by
  let r := fun j => U x j / T x j
  let dr := fun j => (C j*T x j-U x j*B j) / T x j^2
  let flux := fun j => m^2 * (r j - r (j-1)) + dr j * r (j-1)
  have du (j : ZMod h) := (u j).fun_div (t j) (reg j)
  have localD (j : ZMod h) : HasDerivAt
      (fun y => V y j / T y j - U y j / T y j * (U y (j+1) / T y (j+1)))
      (flux j - flux (j+1)) x := by
    have d := ((v j).fun_div (t j) (reg j)).sub ((du j).mul (du (j+1)))
    have bal := balance (reg j) (reg (j-1)) (reg (j+1)) (e j) (f j)
    convert d using 1
    simp only [flux, add_sub_cancel_right, r, dr, bal]
    ring
  have s := HasDerivAt.fun_sum (u := Finset.univ) (fun j _ => localD j)
  have shift : ∑ j, flux (j+1) = ∑ j, flux j := Equiv.sum_comp (Equiv.addRight 1) flux
  rw [Finset.sum_sub_distrib, shift, sub_self] at s
  exact s

end Toda.Hirota
