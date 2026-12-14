import Thermal
import SemigroupVacuum
import Mathlib.Analysis.CStarAlgebra.Spectrum
import Mathlib.Analysis.CStarAlgebra.ContinuousLinearMap
open Filter Topology MeasureTheory ContinuousLinearMap InnerProductSpace
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer.Pair
variable {H X : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]
    (F : Pair μ H) (he : ∀ p, F.v p = F.u p)
include he

theorem gram_symm (x y : H) :
    inner ℂ (F.op x) y = inner ℂ x (F.op y) := by
  rw [← inner_conj_symm,matrix_element,matrix_element,← integral_conj]
  simp only [he,map_mul,inner_conj_symm,mul_comm]

theorem gram_adjoint : IsSelfAdjoint F.op := by
  change adjoint F.op = F.op
  apply ContinuousLinearMap.ext
  intro x
  apply ext_inner_left ℂ
  intro y
  rw [adjoint_inner_right,gram_symm F he]

theorem gram_positive (x : H) : 0 ≤ (inner ℂ x (F.op x)).re := by
  have h : inner ℂ x (F.op x) = ((∫ p, ‖inner ℂ x (F.u p)‖^2 ∂μ : ℝ) : ℂ) := by
    rw [matrix_element,← integral_complex_ofReal]
    apply integral_congr_ae
    refine Eventually.of_forall fun p => ?_
    dsimp only
    rw [he,← inner_conj_symm (F.u p) x,RCLike.conj_mul,Complex.ofReal_pow]
    rfl
  rw [h,Complex.ofReal_re]
  exact integral_nonneg fun _ => sq_nonneg _

theorem gram_power (n : ℕ) (x : H) : 0 ≤ (inner ℂ x ((F.op^n) x)).re := by
  induction n using Nat.strong_induction_on generalizing x with
  | ind n ih =>
    match n with
    | 0 =>
      rw [pow_zero]
      change 0 ≤ (inner ℂ x x).re
      exact (inner_self_nonneg (𝕜 := ℂ) (x := x))
    | 1 => rw [pow_one]; exact gram_positive F he x
    | k+2 =>
      rw [pow_succ',mul_apply_eq_comp,← gram_symm F he,pow_succ,mul_apply_eq_comp]
      exact ih k (by omega) (F.op x)

variable [TopologicalSpace.SeparableSpace H]

theorem diagonal_le (n : ℕ) (x : H) (hx : ‖x‖ = 1) :
    (inner ℂ x ((F.op^(n+1)) x)).re ≤ (tr (F.op^(n+1))).re := by
  have ho : Orthonormal ℂ ((↑) : ({x} : Set H) → H) := by
    constructor
    · rintro ⟨y,hy⟩; rw [Set.mem_singleton_iff] at hy; simp [hy,hx]
    · intro i j hij
      exact (hij (Subsingleton.elim _ _)).elim
  obtain ⟨w,b,hsub,hb⟩ := ho.exists_hilbertBasis_extension
  have hh : HasSum (fun i => inner ℂ (b i) ((F.op^(n+1)) (b i))) (tr (F.op^(n+1))) := by
    rw [tr_power,pow_succ]
    exact F.diagonal b _
  let i : w := ⟨x,hsub (Set.mem_singleton x)⟩
  have h := hh.mapL Complex.reCLM
  have hn := h.summable.le_tsum i (fun j _ => gram_power F he (n+1) (b j))
  rw [h.tsum_eq] at hn
  rw [hb] at hn
  exact hn

theorem gram_trace (n : ℕ) {ρ : ℝ} (hr : 0 < ρ)
    (hs : spectralRadius ℂ F.op = ENNReal.ofReal ρ)
    (hv : Module.End.HasEigenvalue F.op.toLinearMap (ρ:ℂ)) :
    ‖F.op‖^(n+1) ≤ (tr (F.op^(n+1))).re := by
  have hn : ‖F.op‖ = ρ := by
    rw [(gram_adjoint F he).spectralRadius_eq_nnNorm] at hs
    simpa [ENNReal.toReal_ofReal hr.le] using congrArg ENNReal.toReal hs
  have hl : Leading F.op ρ := by
    refine ⟨hr,hv,fun z hz => ?_⟩
    have : Nontrivial H := by
      obtain ⟨v,hh⟩ := hv.exists_hasEigenvector
      exact ⟨v,0,hh.2⟩
    exact (spectrum.norm_le_norm_of_mem hz).trans hn.le
  obtain ⟨x,hx,hp⟩ := unit_vector hl
  have h := diagonal_le F he n x hx
  rw [hn]
  rw [hp,inner_smul_right,inner_self_eq_norm_sq_to_K,hx,RCLike.ofReal_one,one_pow,mul_one,Complex.ofReal_re] at h
  exact h

end Toda.Transfer.Pair
