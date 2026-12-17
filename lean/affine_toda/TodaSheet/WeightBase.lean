module

public import TodaDet.ProfileNuclearBounds
public import TodaContinuum.Jordan
public import TodaContinuum.Limit
public import Mathlib.MeasureTheory.Integral.Bochner.SumMeasure
public import Mathlib.MeasureTheory.MeasurableSpace.Prod

@[expose] public section
noncomputable section
namespace Toda.Weight
open Filter MeasureTheory Toda.WeakDomain Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} {a : ZMod h} {m : ℝ} {ξ : ℂ}

abbrev Aux (m : ℝ) (a : ZMod h) := Lp ℂ 2 (measure m a)
abbrev H := Lp ℂ 2 (volume : Measure ℝ)

theorem slices (m : ℝ) (a : ZMod h) :
    measure m a = Measure.sum (fun i : Fin h =>
      Measure.map (fun x => (x,i)) (Physical.μ (particleMass m a))) := by
  have : SFinite (Physical.μ (particleMass m a)) := by unfold Physical.μ; infer_instance
  rw [CyclicLimit.measure,Measure.count,Measure.prod_sum_right]
  simp only [Measure.prod_dirac]

theorem ae_iff (m : ℝ) (a : ZMod h) (p : ℝ × Fin h → Prop) :
    (∀ᵐ t ∂measure m a, p t) ↔ ∀ i, ∀ᵐ x : ℝ, p (x,i) := by
  rw [slices,Measure.ae_sum_iff]
  exact forall_congr' fun i =>
    (measurableEmbedding_prod_mk_right i).ae_map_iff.trans (Physical.equivalent _)

theorem integrals {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : ℝ × Fin h → E} (ok : Integrable F (measure m a)) :
    (∫ s, F s ∂measure m a) =
      ∑ i, ∫ x, F (x,i) ∂Physical.μ (particleMass m a) := by
  rw [slices] at ok ⊢
  rw [integral_sum_measure ok,tsum_fintype]
  exact Finset.sum_congr rfl fun i _ => (measurableEmbedding_prod_mk_right i).integral_map F

theorem column (g : Aux m a) (j : Fin h) :
    MemLp (fun x => g (x,j)) 2 (Physical.μ (particleMass m a)) := by
  apply ((measurableEmbedding_prod_mk_right j).memLp_map_measure_iff (g := ⇑g)).mp
  apply (Lp.memLp g).mono_measure
  rw [slices]
  exact Measure.le_sum (fun i : Fin h => Measure.map (fun x => (x,i)) (Physical.μ (particleMass m a))) j

theorem column_bound (g : Aux m a) (j : Fin h) :
    (∫ x, ‖g (x,j)‖^2 ∂Physical.μ (particleMass m a)) ≤ ‖g‖^2 := by
  rw [NuclearDet.square g EventuallyEq.rfl,integrals (Lp.memLp g).norm.integrable_sq]
  exact Finset.single_le_sum (f := fun i => ∫ x, ‖g (x,i)‖^2 ∂Physical.μ (particleMass m a))
    (fun i _ => integral_nonneg fun _ => sq_nonneg _) (Finset.mem_univ j)

theorem decay {d : ℝ} (hd : 0 < d) (x : ℝ) : Physical.density d x ≤ 1 :=
  Real.exp_le_one_iff.mpr (neg_nonpos.mpr (mul_nonneg hd.le (abs_nonneg x)))

theorem dominated {d : ℝ} (hd : 0 < d) : Physical.μ d ≤ volume := by
  calc
    _ ≤ (volume : Measure ℝ).withDensity 1 :=
      withDensity_mono (Eventually.of_forall fun x => ENNReal.ofReal_le_one.mpr (decay hd x))
    _ = _ := withDensity_one

theorem integrals_complex {F : ℝ × Fin h → ℂ} (ok : Integrable F (measure m a)) :
    (∫ s, F s ∂measure m a) =
      ∑ i, ∫ x, F (x,i) ∂Physical.μ (particleMass m a) := integrals ok

theorem integrable_column {F : ℝ × Fin h → ℂ} (ok : Integrable F (measure m a)) (j : Fin h) :
    Integrable (fun x => F (x,j)) (Physical.μ (particleMass m a)) := by
  apply ((measurableEmbedding_prod_mk_right j).integrable_map_iff (g := F)).mp
  apply ok.mono_measure
  rw [slices]
  exact Measure.le_sum (fun i : Fin h => Measure.map (fun x => (x,i)) (Physical.μ (particleMass m a))) j

end Toda.Weight
