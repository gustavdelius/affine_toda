module

public import TodaHeat.LaplaceTraceBase
public import TodaDet.Intrinsic
public import TodaContinuum.Jordan
public import Mathlib.MeasureTheory.Measure.SeparableMeasure

/-! Finite Hilbert expansions on each component preserve the physical
hyperplane. Subtracting the zeroth coordinate column puts every
individual probe vector back in that hyperplane. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory
open Toda.Modal (plane)
open Toda.WeakDomain (State)
open scoped InnerProductSpace
abbrev WaveL2 : Type := Lp ℂ 2 (volume : Measure ℝ)
variable {h : ℕ} [NeZero h] {β : Type} (e : HilbertBasis β ℂ WaveL2) (s : Finset β)

def column (i : ZMod h) : WaveL2 →L[ℂ] plane h :=
  (ContinuousLinearMap.single ℂ (fun _ : ZMod h => WaveL2) i -
   ContinuousLinearMap.single ℂ (fun _ : ZMod h => WaveL2) 0).codRestrict (plane h) (by
     intro x
     change ∑ j : ZMod h, ((Pi.single i x : State (ZMod h)) j - (Pi.single (0 : ZMod h) x : State (ZMod h)) j) = 0
     simp [Finset.sum_sub_distrib,Pi.single_apply])

def component (i : ZMod h) : plane h →L[ℂ] WaveL2 :=
  (ContinuousLinearMap.proj i).comp (plane h).subtypeL

theorem reassemble (f : ZMod h → WaveL2) (hf : ∑ i, f i = 0) :
    (∑ i, column i (f i)).val = f := by
  let S := ContinuousLinearMap.single ℂ (fun _ : ZMod h => WaveL2)
  change (plane h).subtypeL (∑ i, column i (f i)) = _
  rw [map_sum]
  change (∑ i, (S i (f i) - S 0 (f i))) = _
  rw [Finset.sum_sub_distrib,← map_sum,hf,map_zero,sub_zero]
  funext i
  simp [S,Finset.sum_apply,Pi.single_apply]

def clip : WaveL2 →L[ℂ] WaveL2 :=
  ∑ j ∈ s, (innerSL ℂ (e j)).smulRight (e j)

theorem clip_apply (x : WaveL2) : clip e s x = Feature.proj e s x := by
  rw [Feature.proj_eq]
  simp only [clip,sum_apply,ContinuousLinearMap.smulRight_apply,innerSL_apply_apply]

def cutoff (h : ℕ) [NeZero h] : plane h →L[ℂ] plane h :=
  ∑ i : ZMod h, (column i).comp ((clip e s).comp (component i))

theorem cutoff_apply (x : plane h) :
    (cutoff e s h x).val = fun i => Feature.proj e s (x.val i) := by
  have hx : ∑ i, x.val i = 0 := x.property
  have z : ∑ i, clip e s (x.val i) = 0 := by rw [← map_sum,hx,map_zero]
  simp only [cutoff,sum_apply,ContinuousLinearMap.comp_apply]
  exact (reassemble _ z).trans (funext fun i => clip_apply e s _)

theorem cutoff_bound (h : ℕ) [NeZero h] : ‖cutoff e s h‖ ≤ 1 := by
  refine ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun x => ?_
  rw [one_mul]
  change ‖(cutoff e s h x).val‖ ≤ ‖x.val‖
  rw [cutoff_apply,pi_norm_le_iff_of_nonneg (norm_nonneg _)]
  exact fun i => (Feature.proj_norm e s _).trans (norm_le_pi_norm x.val i)

def probe (h : ℕ) [NeZero h] : (plane h →L[ℂ] plane h) →L[ℂ] ℂ :=
  ∑ i : ZMod h, ∑ j ∈ s, ((innerSL ℂ (e j)).comp (component i)).comp
    (ContinuousLinearMap.apply ℂ (plane h) (column i (e j)))

theorem probe_rank (x : plane h) (v : plane h →L[ℂ] ℂ) :
    probe e s h (v.smulRight x) = v (cutoff e s h x) := by
  simp only [probe,cutoff,clip,sum_apply,ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.apply_apply,ContinuousLinearMap.smulRight_apply,
    map_sum,map_smul,smul_eq_mul]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => mul_comm _ _

def planeTrace (h : ℕ) [NeZero h] : PartialTrace (plane h) := by
  let b := (exists_hilbertBasis ℂ WaveL2).choose_spec.choose
  have : Fact ((2 : ENNReal) ≠ ⊤) := ⟨by norm_num⟩
  have := Det.basis_countable b
  letI := Classical.decEq (exists_hilbertBasis ℂ WaveL2).choose
  have a := exists_seq_monotone_tendsto_atTop_atTop
    (Finset (exists_hilbertBasis ℂ WaveL2).choose)
  let u := a.choose
  have l : Tendsto u atTop atTop := a.choose_spec.2
  exact ⟨fun n => cutoff b (u n) h,fun n => probe b (u n) h,
    ⟨1,zero_le_one,fun n => cutoff_bound b (u n) h⟩,by
      intro x
      apply tendsto_subtype_rng.mpr
      simp only [cutoff_apply]
      exact tendsto_pi_nhds.mpr fun i => (Feature.proj_limit b (x.val i)).comp l,
    fun n => probe_rank b (u n)⟩

end Toda.Heat
