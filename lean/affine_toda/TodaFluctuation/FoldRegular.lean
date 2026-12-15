module

public import TodaFluctuation.FoldMode
public import Mathlib.Algebra.Polynomial.Roots
public import Mathlib.Analysis.SpecialFunctions.Complex.Log

/-! Regular phases exist. The ray through 1 + iy misses all the roots
of the finitely many tau polynomials if its slope avoids a finite set.
The folded modes transform by the root involution αⱼ ↦ α₋ⱼ. -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Toda.Classical (wave)

variable {n : ℕ} [NeZero (2*n)]

def polynomial (a : ℕ) (j : ZMod (2*n)) : Polynomial ℂ :=
  1 + Polynomial.C (symmetricWave a j) * Polynomial.X +
    Polynomial.C ((Real.cos (theta n a):ℂ)^2) * Polynomial.X ^ 2

theorem eval_tau (a : ℕ) (j : ZMod (2*n)) (ξ : ℂ) (μ x : ℝ) :
    (polynomial a j).eval (Complex.exp ξ * R μ x) =
      tau (C a ξ j) (D n a ξ) μ x := by
  simp [polynomial, tau, C, D, symmetricWave]
  ring

theorem exists_regular (n a : ℕ) [NeZero (2*n)] : ∃ ξ : ℂ, ∀ μ : ℝ, Regular n a ξ μ := by
  classical
  let roots := Finset.univ.biUnion (fun j : ZMod (2*n) => (polynomial a j).roots.toFinset)
  obtain ⟨y,hy⟩ := (roots.image (fun z => z.im / z.re)).exists_notMem
  let w : ℂ := 1 + (y:ℂ)*Complex.I
  have hw : w ≠ 0 := by
    intro e
    have e' := congrArg Complex.re e
    simp [w] at e'
  refine ⟨Complex.log w, ?_⟩
  intro μ j x e
  let z := w * R μ x
  have hp : polynomial a j ≠ 0 := by
    intro he
    have he' := congrArg (Polynomial.eval (0:ℂ)) he
    simp [polynomial] at he'
  have hz : z ∈ roots := by
    refine Finset.mem_biUnion.mpr ⟨j, Finset.mem_univ _, Multiset.mem_toFinset.mpr
      ((Polynomial.mem_roots hp).mpr ?_)⟩
    rw [← eval_tau, Complex.exp_log hw] at e
    exact e
  apply hy
  refine Finset.mem_image.mpr ⟨z, hz, ?_⟩
  have hr : R μ x = (Real.exp (μ*x):ℂ) := by rw [R, Complex.ofReal_exp, Complex.ofReal_mul]
  simp [z, w, hr, -Complex.ofReal_exp, Real.exp_ne_zero]

theorem C_neg (a : ℕ) (ξ : ℂ) (j : ZMod (2*n)) : C a ξ (-j) = C a ξ j := by
  simp only [C, wave, neg_mul, mul_neg, neg_neg]
  rw [add_comm]

theorem wave_neg (j : ZMod (2*n)) : wave n (-j) = wave n j := by
  rw [wave, wave, mul_neg, ← neg_mul, neg_last]

theorem head_invariant (a : ℕ) (ξ : ℂ) (μ : ℝ) (j : ZMod (2*n)) (x : ℝ) :
    modeHead a ξ μ (1-j) x = -modeHead a ξ μ j x := by
  rw [modeHead, modeHead, sub_right_comm, sub_self, zero_sub,
    ← neg_sub j 1, wave_neg, C_neg, wave_neg, C_neg, neg_sub]

theorem tangent_invariant (a : ℕ) (ξ : ℂ) (μ : ℝ) (j : ZMod (2*n)) (x : ℝ) :
    modeTangent a ξ μ (1-j) x = -modeTangent a ξ μ j x := by
  rw [modeTangent, modeTangent, sub_right_comm, sub_self, zero_sub,
    ← neg_sub j 1, wave_neg, C_neg, wave_neg, C_neg, neg_sub]

end Toda.Folded
