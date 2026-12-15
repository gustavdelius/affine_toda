module

public import TodaClassical.Hirota
public import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap
public import Mathlib.MeasureTheory.Integral.IntegralEqImproper

/-! The parity argument for prp-theta-reality, with regular solutions as
the domain and the analytic obligations of a charge recorded separately. -/
@[expose] public section
noncomputable section
namespace Toda.Theta
open Complex MeasureTheory
open scoped ComplexConjugate

theorem reality {S D : Type*} (T : S → S) (data : S → D) (Q : S → ℂ) (ε : ℂ)
    (parity : ∀ u, Q (T u) = ε * conj (Q u))
    (reduced : ∀ u v, data u = data v → Q u = Q v)
    (u : S) (inv : data (T u) = data u) : Q u = ε * conj (Q u) :=
  (reduced (T u) u inv).symm.trans (parity u)

theorem parity_components (z ε : ℂ) (e : z = ε * conj z) :
    (ε = 1 → z.im = 0) ∧ (ε = -1 → z.re = 0) := by
  constructor
  · intro h
    rw [h, one_mul] at e
    exact conj_eq_iff_im.mp e.symm
  · intro h
    rw [h, neg_one_mul] at e
    have h' := congrArg Complex.re e
    rw [neg_re, conj_re] at h'
    linarith

structure Charge (S : Type*) where
  density : S → ℝ → ℂ
  converges : ∀ u, Integrable (density u)

def total {S : Type*} (J : Charge S) (u : S) := ∫ x, J.density u x

theorem integral_reality {S D : Type*} (T : S → S) (data : S → D) (J : Charge S)
    (ε : ℂ) (parity : ∀ u x, J.density (T u) x = ε * conj (J.density u x))
    (reduced : ∀ u v, data u = data v → total J u = total J v)
    (u : S) (inv : data (T u) = data u) : total J u = ε * conj (total J u) := by
  refine reality T data (total J) ε ?_ reduced u inv
  intro v
  unfold total
  simp_rw [parity]
  rw [integral_const_mul, integral_conj]

section Densities
variable {A J : Type*} [Fintype A] [Fintype J]

def reflect (x : A → ℂ) (i : A) := -conj (x i)

omit [Fintype A] in
theorem involutive (x : A → ℂ) : reflect (reflect x) = x := by
  funext i
  simp [reflect]

def potential (α : J → A → ℝ) (n : J → ℝ) (m β : ℝ) (x : A → ℂ) :=
  (m:ℂ)^2 / β^2 * ∑ j, (n j:ℂ) *
    (1 - exp (I * β * ∑ i, (α j i:ℂ) * x i))

theorem potential_parity (α : J → A → ℝ) (n : J → ℝ) (m β : ℝ) (x : A → ℂ) :
    potential α n m β (reflect x) = conj (potential α n m β x) := by
  simp only [potential, reflect, ← exp_conj, map_mul, map_div₀, map_pow, map_sum, map_sub,
    map_one, conj_I, conj_ofReal, neg_mul, mul_neg, Finset.sum_neg_distrib]

def energy (α : J → A → ℝ) (n : J → ℝ) (m β : ℝ) (x t s : A → ℂ) :=
  (∑ i, (t i ^ 2 + s i ^ 2))/2 + potential α n m β x

def momentum (t s : A → ℂ) := -(∑ i, t i * s i)

theorem density_parity (α : J → A → ℝ) (n : J → ℝ) (m β : ℝ) (x t s : A → ℂ) :
    energy α n m β (reflect x) (reflect t) (reflect s) = conj (energy α n m β x t s) ∧
    momentum (reflect t) (reflect s) = conj (momentum t s) := by
  unfold energy momentum
  rw [potential_parity]
  simp [reflect, conj_ofNat]

end Densities

section Reduced
variable {N : Type*} [Fintype N]

def chargeSum (M : N → ℝ) (θ : N → ℂ) (f : ℂ → ℂ) :=
  ∑ i, (M i : ℂ) * f (θ i)

/-- Equality of multisets represented by a permutation of their indices. -/
theorem reduced_sum_real (M : N → ℝ) (θ : N → ℂ) (σ : Equiv.Perm N)
    (hm : ∀ i, M (σ i) = M i) (hr : ∀ i, θ (σ i) = conj (θ i))
    (f : ℂ → ℂ) (hf : ∀ z, f (conj z) = conj (f z)) :
    (chargeSum M θ f).im = 0 := by
  apply conj_eq_iff_im.mp
  unfold chargeSum
  conv_rhs => rw [← Equiv.sum_comp σ]
  simp only [map_sum, map_mul, conj_ofReal, hm, hr, hf]

theorem energy_momentum_real (M : N → ℝ) (θ : N → ℂ) (σ : Equiv.Perm N)
    (hm : ∀ i, M (σ i) = M i) (hr : ∀ i, θ (σ i) = conj (θ i)) :
    (chargeSum M θ cosh).im = 0 ∧ (chargeSum M θ sinh).im = 0 :=
  ⟨reduced_sum_real M θ σ hm hr _ cosh_conj, reduced_sum_real M θ σ hm hr _ sinh_conj⟩

theorem real_rapidities (M θ : N → ℝ) :
    (chargeSum M (fun i => θ i) cosh).im = 0 ∧ (chargeSum M (fun i => θ i) sinh).im = 0 :=
  energy_momentum_real M _ (Equiv.refl _) (fun _ => rfl) (fun i => (conj_ofReal (θ i)).symm)

end Reduced
end Toda.Theta
