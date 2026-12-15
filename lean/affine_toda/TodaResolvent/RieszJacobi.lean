module

public import Mathlib.Analysis.Matrix.Normed
public import Mathlib.Analysis.Calculus.Deriv.Polynomial
public import Mathlib.Analysis.Calculus.LogDeriv
public import Mathlib.Analysis.Normed.Module.FiniteDimension
public import Mathlib.LinearAlgebra.Matrix.Charpoly.Coeff
public import Mathlib.Analysis.Complex.LocallyUniformLimit

/-! Finite matrix Jacobi identity and converging determinant approximants. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz

open Matrix Polynomial Filter Topology
open scoped Matrix.Norms.Elementwise
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

theorem det_smooth (A : Matrix ι ι ℂ) :
    DifferentiableAt ℂ (fun M : Matrix ι ι ℂ => M.det) A := by
  simp_rw [Matrix.det_apply']
  apply DifferentiableAt.fun_sum
  intro σ _
  apply DifferentiableAt.const_mul
  let L := fun i => (Matrix.entryLinearMap ℂ ℂ (σ i) i).toContinuousLinearMap
  exact (HasFDerivAt.finsetProd (u := Finset.univ) (g := fun i => ⇑(L i))
    (g' := L) (fun i _ => (L i).hasFDerivAt)).differentiableAt

theorem line_one (B : Matrix ι ι ℂ) :
    HasDerivAt (fun z : ℂ => (1 + z • B).det) B.trace 0 := by
  let p : Polynomial ℂ := (1 + (X : Polynomial ℂ) • B.map C).det
  have val (z : ℂ) : p.eval z = (1 + z • B).det := by
    rw [← coe_evalRingHom]
    unfold p
    rw [RingHom.map_det]
    congr 1
    ext i j
    simp [Matrix.one_apply]
    rw [apply_ite (eval z), eval_one, eval_zero, mul_comm z]
  have d := p.hasDerivAt 0
  simp only [val] at d
  rw [← derivative_det_one_add_X_smul]
  exact d

theorem line_det (A B : Matrix ι ι ℂ) (ha : A.det ≠ 0) :
    HasDerivAt (fun z : ℂ => (A + z • B).det) (A.det * (A⁻¹ * B).trace) 0 := by
  have d := (line_one (A⁻¹*B)).const_mul A.det
  simpa only [← det_mul, Matrix.mul_add, Matrix.mul_one, Matrix.mul_smul,
    Matrix.mul_nonsing_inv_cancel_left _ _ (isUnit_iff_ne_zero.mpr ha)] using! d

theorem jacobi {Q : ℂ → Matrix ι ι ℂ} {w : ℂ}
    (hq : DifferentiableAt ℂ Q w) (hw : (Q w).det ≠ 0) :
    logDeriv (fun z => (Q z).det) w = ((Q w)⁻¹ * deriv Q w).trace := by
  have hd := (det_smooth (Q w)).hasFDerivAt
  have l : HasDerivAt (fun z : ℂ => Q w + z • deriv Q w) (deriv Q w) 0 := by
    simpa only [one_smul] using! (((hasDerivAt_id' (0:ℂ)).smul_const (deriv Q w)).const_add (Q w))
  have j := (hd.comp_hasDerivAt_of_eq _ l (by simp)).unique (line_det _ _ hw)
  have d := hd.comp_hasDerivAt w hq.hasDerivAt
  exact (congrArg (fun k : ℂ => k / (Q w).det) (d.deriv.trans j)).trans
    (mul_div_cancel_left₀ _ hw)

theorem jacobi_limit {β : Type*} {J : β → Type*}
    [∀ i, Fintype (J i)] [∀ i, DecidableEq (J i)] {l : Filter β}
    (Q : ∀ i, ℂ → Matrix (J i) (J i) ℂ) {U : Set ℂ} {d : ℂ → ℂ} {w : ℂ}
    (hu : IsOpen U) (hw : w ∈ U) (hn : d w ≠ 0)
    (hq : ∀ᶠ i in l, DifferentiableOn ℂ (Q i) U)
    (hd : TendstoLocallyUniformlyOn (fun i z => (Q i z).det) d l U) :
    Tendsto (fun i => ((Q i w)⁻¹ * deriv (Q i) w).trace) l (𝓝 (logDeriv d w)) := by
  have h := hd.tendsto_at hw
  have ha : ∀ᶠ i in l, DifferentiableOn ℂ (fun z => (Q i z).det) U := by
    filter_upwards [hq] with i hi
    exact fun z hz => (det_smooth (Q i z)).comp_differentiableWithinAt z (hi z hz)
  have k := (hd.deriv ha hu).tendsto_at hw
  apply (k.div h hn).congr'
  filter_upwards [hq,h.eventually_ne hn] with i hi ne
  exact jacobi (hi.differentiableAt (hu.mem_nhds hw)) ne

end Toda.Riesz
