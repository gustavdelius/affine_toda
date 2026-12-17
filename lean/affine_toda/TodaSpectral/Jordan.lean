module

public import Mathlib.Analysis.Analytic.Uniqueness
public import Mathlib.Analysis.Analytic.Constructions
public import Mathlib.Analysis.Analytic.Order
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.LinearAlgebra.LinearIndependent.Basic

/-! Local Taylor coefficients for an analytic operator pencil. D can carry a
stronger norm than E. In particular the differential expression need not be
bounded on E. Membership in a global operator domain is a separate issue. -/
@[expose] public section
noncomputable section
namespace Toda.Jordan
open Filter Topology

variable {D E : Type*} [NormedAddCommGroup D] [NormedSpace ℂ D]
  [NormedAddCommGroup E] [NormedSpace ℂ E]

def series (a : ℕ → E) : FormalMultilinearSeries ℂ ℂ E :=
  fun n => ContinuousMultilinearMap.mkPiRing ℂ (Fin n) (a n)

theorem coeff (a : ℕ → E) (n : ℕ) : (series a).coeff n = a n := by
  simp [FormalMultilinearSeries.coeff, series]

def shift (a : ℕ → E) : ℕ → E
  | 0 => 0
  | n+1 => a n

variable {u : ℂ → D} {p : FormalMultilinearSeries ℂ ℂ D} {z : ℂ}

theorem mapped (h : HasFPowerSeriesAt u p z) (A : D →L[ℂ] E) :
    HasFPowerSeriesAt (fun w => A (u w)) (series (fun n => A (p.coeff n))) z := by
  apply hasFPowerSeriesAt_iff.mpr
  filter_upwards [hasFPowerSeriesAt_iff.mp h] with x hx
  simpa only [Function.comp_def, coeff, map_smul] using (hx.map A A.continuous)

theorem shifted (h : HasFPowerSeriesAt u p z) (J : D →L[ℂ] E) :
    HasFPowerSeriesAt (fun w => (w-z) • J (u w))
      (series (shift (fun n => J (p.coeff n)))) z := by
  apply hasFPowerSeriesAt_iff.mpr
  filter_upwards [hasFPowerSeriesAt_iff.mp (mapped h J)] with x hx
  apply (hasSum_nat_add_iff' 1).mp
  simpa only [coeff, shift, pow_succ', mul_smul, add_sub_cancel_left,
    Finset.sum_range_one, smul_zero, sub_zero] using hx.const_smul x

/-- A is the shifted expression 𝒜 − z, J the inclusion. Compare the full
analytic families, rather than assuming the Jordan relations. -/
theorem recursion (h : HasFPowerSeriesAt u p z) (A J : D →L[ℂ] E)
    (he : ∀ᶠ w in 𝓝 z, A (u w) = (w-z) • J (u w)) :
    A (p.coeff 0) = 0 ∧ ∀ j : ℕ, A (p.coeff (j+1)) = J (p.coeff j) := by
  have e := (mapped h A).eq_formalMultilinearSeries_of_eventually (shifted h J) he
  have t (n : ℕ) := congrArg (fun q : FormalMultilinearSeries ℂ ℂ E => q.coeff n) e
  simp only [coeff] at t
  exact ⟨t 0, fun j => t (j+1)⟩

/-- The eigenvector heading a nontrivial chain is isotropic for a symmetric
bilinear pairing. The expression here is already shifted by the eigenvalue. -/
theorem neutral {V : Type*} [AddCommGroup V] [Module ℂ V]
    (B : V →ₗ[ℂ] V →ₗ[ℂ] ℂ) (T : V → V) (x y : V)
    (symm : ∀ a b, B (T a) b = B a (T b)) (hx : T x = 0) (hy : T y = x) :
    B x x = 0 := by
  calc
    B x x = B (T y) x := by rw [hy]
    _ = B y (T x) := symm y x
    _ = 0 := by rw [hx, map_zero]

end Toda.Jordan
