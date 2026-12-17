module

public import TodaSheet.WeightBase
public import TodaSheet.ModeProjection
public import TodaDet.Kernel
public import TodaContinuum.Operator
public import TodaNet.PairBase

/-! Project the source in the weighted space into one free channel. -/
@[expose] public section
noncomputable section
namespace Toda.Sheet
open Filter Topology MeasureTheory Toda.WeakDomain Toda.Modal
open Toda.CyclicLimit (Particle sheet first second kernel determinant good finite)
open Toda.Classical (particleMass)
open Toda.Weight (Aux)
open Toda.FreeMode (project assemble)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

variable {L : State (ZMod h) →L[ℂ] Aux m a} {B : Aux m a →L[ℂ] State (ZMod h)}
    (b : ∀ g i, ∀ᵐ x : ℝ, B g i x = ∑ j : Fin h,
      Physical.delta m a ξ i (ZMod.finEquiv h j) x * g (x,j))

include b in
theorem projected (g : Aux m a) (c : Particle h) :
    ∀ᵐ x : ℝ, project c (B g) x = (Physical.density (particleMass m a) x : ℂ) *
      ∑ j : Fin h, first m a ξ x c j * g (x,j) := by
  filter_upwards [FreeMode.project_ae c (B g),ae_all_iff.mpr (b g)] with x p t
  simp only [p,t,first,Matrix.of_apply,Matrix.mul_apply,Finset.sum_mul,Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  apply Finset.sum_congr rfl
  intro i _
  rw [Physical.factor]
  ring

def row (m : ℝ) (a : ZMod h) (ξ z : ℂ) (g : Aux m a) (c : Particle h)
    (x : ℝ) (t : ℝ × Fin h) :=
  Pais.green (Regular.rate m c.val z) x t.1 * first m a ξ t.1 c t.2 * g t

theorem integrable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (hz : z ∈ sheet h m) (g : Aux m a) (c : Particle h) (x : ℝ) :
    Integrable (row m a ξ z g c x) (CyclicLimit.measure m a) := by
  have := finite hm ha
  let k := Regular.rate m c.val z
  have p : 0 < k.re := PairNet.positive hz c
  have u : Det.BC (fun t : ℝ × Fin h => Pais.green k x t.1) := by
    refine ⟨by unfold Pais.green; fun_prop,1/‖2*k‖,by positivity,fun t => ?_⟩
    rw [Pais.green,norm_div]
    apply div_le_div_of_nonneg_right _ (norm_nonneg _)
    rw [Complex.norm_exp,Real.exp_le_one_iff,Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,
      mul_zero,sub_zero,Complex.neg_re]
    exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr p.le) (abs_nonneg _)
  have r := u.mul (Det.U₁ hm ha reg c)
  obtain ⟨_,_,q⟩ := r.bound
  exact ((Lp.memLp g).integrable (by norm_num)).bdd_mul r.cont.aestronglyMeasurable
    (Eventually.of_forall q)

include b in
theorem integrate (g : Aux m a) (c : Particle h) (x : ℝ)
    (i : Integrable (row m a ξ z g c x) (CyclicLimit.measure m a)) :
    (∫ t, row m a ξ z g c x t ∂CyclicLimit.measure m a) =
      ∫ y, Pais.green (Regular.rate m c.val z) x y * project c (B g) y := by
  rw [Weight.integrals_complex i,← integral_finsetSum _ (fun j _ => Weight.integrable_column i j),
    Physical.integral]
  apply integral_congr_ae
  filter_upwards [projected b g c] with y e
  simp only [e,row,Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => by ring

end Toda.Sheet
