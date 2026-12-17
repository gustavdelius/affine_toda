module

public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Tactic.Ring

/-! Bilinear Wronskians of complex vector waves for a symmetric potential.
The independent variable is real. No conjugation is used. -/

@[expose] public section
noncomputable section
namespace Toda.Wronskian
open Complex Filter Topology

structure Wave (ι : Type*) where
  f : ι → ℝ → ℂ
  d : ι → ℝ → ℂ

variable {ι : Type*} [Fintype ι]

abbrev Potential (ι : Type*) := ℝ → ι → ι → ℂ

def action (V : Potential ι) (u : Wave ι) (i : ι) (x : ℝ) : ℂ :=
  ∑ j, V x i j * u.f j x

structure Solves (V : Potential ι) (z : ℂ) (u : Wave ι) : Prop where
  first : ∀ i x, HasDerivAt (u.f i) (u.d i x) x
  second : ∀ i x, HasDerivAt (u.d i) (action V u i x - z * u.f i x) x

def W (u v : Wave ι) (x : ℝ) : ℂ :=
  ∑ i, (u.f i x * v.d i x - u.d i x * v.f i x)

variable {V : Potential ι} {u v : Wave ι} {z w : ℂ}

theorem transpose (hs : ∀ x i j, V x i j = V x j i) (u v : Wave ι) (x : ℝ) :
    ∑ i, u.f i x * action V v i x = ∑ i, action V u i x * v.f i x := by
  simp only [action, Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  rw [hs x i j]
  ring

/-- Lagrange's identity, allowing distinct spectral parameters. -/
theorem lagrange (hs : ∀ x i j, V x i j = V x j i) (hu : Solves V z u) (hv : Solves V w v)
    (x : ℝ) : HasDerivAt (W u v) ((z-w) * ∑ i, u.f i x * v.f i x) x := by
  have localW (i : ι) : HasDerivAt (fun t => u.f i t * v.d i t - u.d i t * v.f i t)
      (u.f i x * action V v i x - action V u i x * v.f i x +
        (z-w)*(u.f i x * v.f i x)) x := by
    have h := ((hu.first i x).mul (hv.second i x)).sub ((hu.second i x).mul (hv.first i x))
    convert h using 1
    ring
  have h := HasDerivAt.fun_sum (u := Finset.univ) (fun i _ => localW i)
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, transpose hs, sub_self, zero_add,
    ← Finset.mul_sum] at h
  exact h

theorem constant (hs : ∀ x i j, V x i j = V x j i) (hu : Solves V z u) (hv : Solves V z v)
    (x y : ℝ) : W u v x = W u v y := by
  have h (t : ℝ) : HasDerivAt (W u v) 0 t := by
    simpa only [sub_self, zero_mul] using lagrange hs hu hv t
  exact is_const_of_deriv_eq_zero (fun t => (h t).differentiableAt)
    (fun t => (h t).deriv) x y

/-- Asymptotic single-channel form after removing exp(κ x). The derivative
limit is required separately, so no derivative of an o(1) term is assumed. -/
structure Tail (l : Filter ℝ) (u : Wave ι) (κ A : ℂ) (a : ι → ℂ) : Prop where
  value : ∀ i, Tendsto (fun x : ℝ => exp (-(κ*x)) * u.f i x) l (𝓝 (A * a i))
  slope : ∀ i, Tendsto (fun x : ℝ => exp (-(κ*x)) * u.d i x) l (𝓝 (κ * (A * a i)))

variable {κ A B : ℂ} {a b : ι → ℂ} {l : Filter ℝ}

/-- The normalized plane-wave factors cancel before going to the limit. -/
theorem tail_limit (hu : Tail l u κ A a) (hv : Tail l v (-κ) B b) :
    Tendsto (W u v) l (𝓝 ((-2*κ*A*B) * ∑ i, a i*b i)) := by
  rw [Finset.mul_sum]
  unfold W
  apply tendsto_finsetSum
  intro i _
  have h := ((hu.value i).mul (hv.slope i)).sub ((hu.slope i).mul (hv.value i))
  have e (x : ℝ) (c d : ℂ) :
      exp (-(κ*x)) * c * (exp (-(-κ*x)) * d) = c*d := by
    rw [mul_mul_mul_comm, ← exp_add, neg_mul, neg_neg, neg_add_cancel, exp_zero, one_mul]
  simp only [e] at h
  rw [show -2*κ*A*B*(a i*b i) =
    A*a i*(-κ*(B*b i)) - κ*(A*a i)*(B*b i) by ring]
  exact h

theorem from_tail [l.NeBot] (hs : ∀ x i j, V x i j = V x j i)
    (hu : Solves V z u) (hv : Solves V z v)
    (tu : Tail l u κ A a) (tv : Tail l v (-κ) B b) (x : ℝ) :
    W u v x = (-2*κ*A*B) * ∑ i, a i*b i := by
  have h : Tendsto (W u v) l (𝓝 (W u v x)) :=
    tendsto_const_nhds.congr' (Eventually.of_forall (fun y => constant hs hu hv x y))
  exact tendsto_nhds_unique h (tail_limit tu tv)

theorem incoming {k : ℂ} (tu : Tail atBot u (I*k) 1 a) (tv : Tail atBot v (I*(-k)) 1 b)
    (pair : ∑ i, a i*b i = 1) :
    Tendsto (W u v) atBot (𝓝 (-2*I*k)) := by
  rw [mul_neg] at tv
  simpa only [pair, mul_one, mul_assoc] using tail_limit tu tv

theorem outgoing {k : ℂ} (tu : Tail atTop u (I*k) A a) (tv : Tail atTop v (I*(-k)) B b)
    (pair : ∑ i, a i*b i = 1) :
    Tendsto (W u v) atTop (𝓝 (-2*I*k*A*B)) := by
  rw [mul_neg] at tv
  simpa only [pair, mul_one, mul_assoc] using tail_limit tu tv

/-- lem-wronskian away from threshold. A = X_b(k) and B = X_bar(-k). -/
theorem transmission {k : ℂ} (hk : k ≠ 0) (hs : ∀ x i j, V x i j = V x j i)
    (hu : Solves V z u) (hv : Solves V z v)
    (ui : Tail atBot u (I*k) 1 a) (vi : Tail atBot v (I*(-k)) 1 b)
    (uo : Tail atTop u (I*k) A a) (vo : Tail atTop v (I*(-k)) B b)
    (pair : ∑ i, a i*b i = 1) :
    A*B = 1 := by
  have e (l : Filter ℝ) [l.NeBot] {w : ℂ} (h : Tendsto (W u v) l (𝓝 w)) :
      W u v 0 = w := by
    have eq : Tendsto (W u v) l (𝓝 (W u v 0)) :=
      tendsto_const_nhds.congr' (Eventually.of_forall (fun t => constant hs hu hv 0 t))
    exact tendsto_nhds_unique eq h
  apply mul_left_cancel₀ (mul_ne_zero (mul_ne_zero (show (-2:ℂ) ≠ 0 by norm_num) I_ne_zero) hk)
  rw [← mul_assoc, mul_one, ← e atTop (outgoing uo vo pair), e atBot (incoming ui vi pair)]

end Toda.Wronskian
