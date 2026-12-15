module

public import TodaResolvent.RieszJacobi
public import Mathlib.LinearAlgebra.Matrix.SchurComplement

/-! Finite Birman–Schwinger determinants on different auxiliary and physical spaces. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz

open Matrix Filter Topology
open scoped Matrix.Norms.Elementwise

section Physical
variable {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]
variable (A : Matrix ι ι ℂ) (L : Matrix κ ι ℂ) (B : Matrix ι κ ℂ) {w : ℂ}

def free (z : ℂ) := A - z • (1 : Matrix ι ι ℂ)
def perturb (z : ℂ) := (1 + L * (free A z)⁻¹ * B).det

theorem affine_deriv (z : ℂ) : HasDerivAt (free A) (-1) z := by
  simpa only [one_smul] using!
    (((hasDerivAt_id' z).smul_const (1 : Matrix ι ι ℂ)).const_sub A)

theorem affine_det (z : ℂ) : DifferentiableAt ℂ (fun t => (free A t).det) z :=
  (det_smooth (free A z)).comp z (affine_deriv A z).differentiableAt

theorem affine_log (ha : (free A w).det ≠ 0) :
    logDeriv (fun t => (free A t).det) w = -((free A w)⁻¹).trace := by
  refine (jacobi (affine_deriv A w).differentiableAt ha).trans ?_
  refine (congrArg (fun X : Matrix ι ι ℂ => ((free A w)⁻¹ * X).trace) (affine_deriv A w).deriv).trans ?_
  rw [Matrix.mul_neg, Matrix.mul_one, Matrix.trace_neg]

theorem ratio (ha : (free A w).det ≠ 0) :
    perturb A L B w = (free (A + B * L) w).det / (free A w).det := by
  have e : free (A + B * L) w = free A w * (1 + (free A w)⁻¹ * B * L) := by
    rw [Matrix.mul_add, Matrix.mul_one, ← Matrix.mul_assoc,
      Matrix.mul_nonsing_inv_cancel_left _ _ (isUnit_iff_ne_zero.mpr ha)]
    exact add_sub_right_comm _ _ _
  rw [perturb, Matrix.mul_assoc L, det_one_add_mul_comm, e, det_mul,
      mul_div_cancel_left₀ _ ha]

theorem ratio_near (ha : (free A w).det ≠ 0) :
    perturb A L B =ᶠ[𝓝 w] (fun z => (free (A + B * L) z).det) /
      (fun z => (free A z).det) := by
  filter_upwards [(affine_det A w).continuousAt.eventually_ne ha] with z hz
  exact ratio A L B hz

theorem finite_log (ha : (free A w).det ≠ 0) (hb : perturb A L B w ≠ 0) :
    logDeriv (perturb A L B) w = ((free A w)⁻¹ - (free (A + B * L) w)⁻¹).trace := by
  have hp : (free (A + B * L) w).det ≠ 0 := by
    intro e
    exact hb (by rw [ratio A L B ha, e, zero_div])
  rw [(logDeriv_congr_nhds (ratio_near A L B ha)).eq_of_nhds,
      logDeriv_div w hp ha (affine_det _ w) (affine_det _ w),
      affine_log _ hp, affine_log _ ha, trace_sub, neg_sub_neg]

end Physical

theorem finite_limit {β : Type*} {J H : β → Type*} [∀ i, Fintype (J i)]
    [∀ i, DecidableEq (J i)] [∀ i, Fintype (H i)] [∀ i, DecidableEq (H i)] {l : Filter β}
    (A : ∀ i, Matrix (H i) (H i) ℂ) (L : ∀ i, Matrix (J i) (H i) ℂ)
    (B : ∀ i, Matrix (H i) (J i) ℂ) {U : Set ℂ} {d : ℂ → ℂ} {w : ℂ}
    (hu : IsOpen U) (hw : w ∈ U) (hn : d w ≠ 0)
    (ha : ∀ᶠ i in l, ∀ z ∈ U, (free (A i) z).det ≠ 0)
    (hd : TendstoLocallyUniformlyOn (fun i => perturb (A i) (L i) (B i)) d l U) :
    Tendsto (fun i => ((free (A i) w)⁻¹ - (free (A i + B i * L i) w)⁻¹).trace)
      l (𝓝 (logDeriv d w)) := by
  have h := hd.tendsto_at hw
  have he : ∀ᶠ i in l, DifferentiableOn ℂ (perturb (A i) (L i) (B i)) U := by
    filter_upwards [ha] with i hi
    intro z hz
    have a := hi z hz
    have b := affine_det (A i + B i * L i) z
    exact ((b.div (affine_det (A i) z) a).congr_of_eventuallyEq
      (ratio_near (A i) (L i) (B i) a)).differentiableWithinAt
  apply (((hd.deriv he hu).tendsto_at hw).div h hn).congr'
  filter_upwards [ha,h.eventually_ne hn] with i hi ne
  exact finite_log (A i) (L i) (B i) (hi w hw) ne

end Toda.Riesz
