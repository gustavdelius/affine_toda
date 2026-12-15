module

public import TodaMatrices.DefectGauge
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
public import Mathlib.Analysis.Calculus.Deriv.Pow

/-! Recovering the positive-type polynomial from the scaled inverse.
A and B are the Cartan factors in the scaled inverse A (1−ζS) B. -/
@[expose] public section
noncomputable section
namespace Toda.Defect
open Filter Topology
variable {h : ℕ}

def geom (ζ : ℂ) (w : Col h) (n : ℕ) (j : ZMod h) :=
  ∑ k ∈ Finset.range n, ζ^k * w (j+k)

theorem telescope (ζ : ℂ) (w : Col h) (n : ℕ) (j : ZMod h) :
    geom ζ w n j - ζ*geom ζ w n (j+1) = w j - ζ^n*w (j+n) := by
  induction n with
  | zero => simp [geom]
  | succ n ih =>
    unfold geom at *
    rw [Finset.sum_range_succ, Finset.sum_range_succ, pow_succ, Nat.cast_succ,
      show j+((n:ZMod h)+1) = j+1+n by ring]
    linear_combination ih

def poly (A B : Col h) (ζ : ℂ) (w : Col h) (j : ZMod h) :=
  geom ζ (fun k => w k / A k) h j / B j

theorem inverse_right (A B : Col h) (ha : ∀ j, A j ≠ 0) (hb : ∀ j, B j ≠ 0)
    (σ l : ℂ) (w : Col h) (j : ZMod h) :
    M σ l (fun i => A i*B i) (fun i => A i*B (i+1)) (poly A B (l/σ) w) j =
      (1-(l/σ)^h)*w j := by
  have e := telescope (l/σ) (fun k => w k / A k) h j
  rw [ZMod.natCast_self, add_zero] at e
  unfold M poly
  rw [mul_assoc, mul_div_cancel₀ _ (hb j), mul_assoc (l/σ), mul_assoc (A j),
    mul_div_cancel₀ _ (hb (j+1)), mul_left_comm (l/σ) (A j), ← mul_sub, e,
    mul_sub, mul_div_cancel₀ _ (ha j), mul_left_comm (A j), mul_div_cancel₀ _ (ha j)]
  ring

theorem inverse_left (A B : Col h) (ha : ∀ j, A j ≠ 0) (hb : ∀ j, B j ≠ 0)
    (σ l : ℂ) (w : Col h) (j : ZMod h) :
    poly A B (l/σ) (M σ l (fun i => A i*B i) (fun i => A i*B (i+1)) w) j =
      (1-(l/σ)^h)*w j := by
  let W := fun j => B j*w j
  have e : (fun k => M σ l (fun i => A i*B i) (fun i => A i*B (i+1)) w k / A k) =
      (fun k => W k - l/σ*W (k+1)) := by
    funext k
    rw [div_eq_iff (ha k)]
    unfold M W
    ring
  unfold poly
  rw [e]
  have a := telescope (l/σ) W h j
  rw [ZMod.natCast_self, add_zero] at a
  unfold geom at *
  simp only [mul_sub, Finset.sum_sub_distrib]
  simp only [Finset.mul_sum] at a
  rw [div_eq_iff (hb j)]
  have eq : (∑ k ∈ Finset.range h, (l/σ)^k * (l/σ * W (j+k+1))) =
      ∑ k ∈ Finset.range h, l/σ * ((l/σ)^k * W (j+1+k)) := by
    apply Finset.sum_congr rfl
    intro k _
    rw [show j+(k:ZMod h)+1 = j+1+k by ring, mul_left_comm]
  rw [eq, a]
  unfold W
  ring

/-- In a matrix algebra, differentiating the constant scaled identity M N = cI
and inserting the gauge equation for M gives the gauge equation for N. -/
theorem inverse_gauge {R : Type*} [Ring R] [Algebra ℂ R] (X Y U V dU dV : R)
    {c : ℂ} (hc : c ≠ 0) (i : U*V = c • (1:R)) (j : V*U = c • (1:R))
    (der : dU*V + U*dV = 0) (gauge : dU = U*X-Y*U) :
    dV = V*Y-X*V := by
  have e := congrArg (fun t => V*t) der
  change V * (dU*V + U*dV) = V*0 at e
  rw [gauge, sub_mul, mul_assoc Y, i, mul_smul_comm, mul_one, mul_add, mul_sub,
    ← mul_assoc, ← mul_assoc V, j, smul_mul_assoc, one_mul, mul_smul_comm,
    ← mul_assoc V U, j, smul_mul_assoc c (1:R) dV, one_mul, mul_zero] at e
  replace e := congrArg (fun a : R => c⁻¹ • a) e
  simp only [smul_mul_assoc, smul_add, smul_sub, inv_smul_smul₀ hc, smul_zero] at e
  exact (eq_neg_of_add_eq_zero_left (add_comm _ _ |>.trans e)).trans (neg_sub _ _)

/-- A continuous entrywise residual which vanishes off the exceptional spectral
set vanishes at its nonzero points as well. -/
theorem extend_spectral (n : ℕ) (hn : n ≠ 0) {z : ℂ} (hz : z ≠ 0)
    (F : ℂ → ℂ) (hf : ContinuousAt F z)
    (hF : ∀ w : ℂ, w ≠ 0 → 1-w^n ≠ 0 → F w = 0) : F z = 0 := by
  by_cases e : 1-z^n = 0
  · have ht := (hasDerivAt_pow n z).tendsto_nhdsNE
      (mul_ne_zero (by exact_mod_cast hn) (pow_ne_zero _ hz))
    have hh : ∀ᶠ w in 𝓝[≠] z, w^n ≠ z^n := ht.eventually self_mem_nhdsWithin
    refine tendsto_nhds_unique_of_eventuallyEq (hf.tendsto.mono_left (show 𝓝[≠] z ≤ 𝓝 z from nhdsWithin_le_nhds))
      tendsto_const_nhds ?_
    filter_upwards [hh, eventually_ne_nhds hz |>.filter_mono nhdsWithin_le_nhds] with w hw hw0
    exact hF w hw0 (sub_ne_zero.mpr (by rw [sub_eq_zero.mp e]; exact Ne.symm hw))
  exact hF z hz e

end Toda.Defect
