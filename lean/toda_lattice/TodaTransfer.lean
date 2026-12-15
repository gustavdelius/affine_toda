import PairVacuum
import WeakKernel
import ParityPair
open Filter Topology ContinuousLinearMap MeasureTheory ProbabilityTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {D J : Type} [Fintype D] [Fintype J]

structure Krein {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    (T P : H →L[ℂ] H) (θ : H → H) : Prop where
  compact : IsCompactOperator T
  trace_bound : ∀ {I : Type} {e f : I → H}, Orthonormal ℂ e → Orthonormal ℂ f →
    ∀ s : Finset I, ∑ i ∈ s, ‖inner ℂ (e i) (T (f i))‖ ≤ 1
  involution : Function.Involutive P
  isometry : ∀ x y, inner ℂ (P x) (P y) = inner ℂ x y
  selfadjoint : adjoint P = P
  adjoint_eq : adjoint T = P.comp (T.comp P)
  symmetric : ∀ x y, inner ℂ (T x) (P y) = inner ℂ x (P (T y))
  theta_inv : Function.Involutive θ
  antiunitary : ∀ x y, inner ℂ (θ x) (θ y) = conj (inner ℂ x y)
  commutes : ∀ x, θ (T x) = T (θ x)
  conjugate : ∀ z, z ∈ spectrum ℂ T ↔ conj z ∈ spectrum ℂ T
  multiplicity : ∀ z, Module.rank ℂ (Module.End.maxGenEigenspace T.toLinearMap z) =
      Module.rank ℂ (Module.End.maxGenEigenspace T.toLinearMap (conj z))

theorem krein_half [DecidableEq D] {C : Matrix D D ℝ} (hC : C.PosSemidef)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) :
    Krein ((half hb q).pair (free C)).op (parity (even_free hC)) (theta (even_free hC)) := by
  let h := even_free hC
  have hm : ∀ x, (half hb q).f (-x) = conj ((half hb q).f x) := weight_parity _ q
  have had := adjoint_pair h hm
  have ht := theta_pair h hm
  refine ⟨Pair.compact _,fun he hf => Pair.trace_bound _ he hf,parity_inv h,parity_inner h,
    ?_,had,krein_form _ _ (parity_inv h) had,theta_inv h,theta_inner h,ht,
    conjugate_spectrum _ _ (theta_inv h) (theta_sub h) (theta_smul h) ht,
    conjugate_multiplicity _ _ (theta_inv h) (theta_sub h) (theta_smul h) ht⟩
  apply ContinuousLinearMap.ext
  intro x
  apply ext_inner_left ℂ
  intro y
  rw [adjoint_inner_right,← parity_inner h y (parity h x),parity_inv h]

end Toda.Transfer

namespace Toda.Cylinder
open Transfer
variable {R J : Type} [Fintype R] [DecidableEq R] [Fintype J]

/-- The spatial free Gaussian is the one-time covariance. The time edge
on that cylinder vanishes. The kinetic kernel here couples two slices. -/
theorem transfer_vacuum (W : ℕ) {a : ℝ} (ha : 0 < a)
    {n : J → ℝ} (hn : ∀ j, 0 ≤ n j) {z : Site 0 W → J → ℝ}
    (hz : ∀ u j, 0 ≤ z u j) (q : J → Field R) :
    let C := covariance R (green 0 W)
    let ν := free C
    let h := even_free (field_pos R 0 W).posSemidef
    let m := half (activity_nonneg a hn hz) (atSites (Site 0 W) q)
    let T := (m.pair ν).op
    (∀ x y : Slice ν, inner ℂ y (T x) =
      ∫ s, m.kernel s.1 s.2 * (x s.2 * conj (y s.1)) ∂ν.prod ν) ∧
    Krein T (parity h) (theta h) ∧
    ∃ ρ : ℝ, 0 < ρ ∧ spectralRadius ℂ T = ENNReal.ofReal ρ ∧
      Module.End.HasEigenvalue T.toLinearMap (ρ:ℂ) ∧
      ∀ w ∈ spectrum ℂ T, w ≠ 0 → -Real.log ρ / a ≤ (-Complex.log w / (a:ℂ)).re := by
  intro C ν h m T
  have hc : C.PosSemidef := (field_pos R 0 W).posSemidef
  exact ⟨m.kernel_matrix, krein_half hc _ _,
    Pair.vacuum (positive_overlap hc (activity_nonneg a hn hz) (atSites (Site 0 W) q))
      (m.k_cont ν) ha⟩

end Toda.Cylinder
