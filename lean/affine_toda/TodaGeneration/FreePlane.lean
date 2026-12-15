module

public import TodaGeneration.FreeDense
public import TodaHeat.LaplaceTracePlane

/-! Restrict the componentwise resolvent to the physical zero-sum
plane. Removing the total sum in coordinate zero preserves density. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter MeasureTheory Toda.Domain Toda.WeakDomain Toda.Modal
open Toda.FreeMode (H)

variable {s : ℝ} {R : H →L[ℂ] H} {h : ℕ} [NeZero h]

def diagonalMap (h : ℕ) [NeZero h] (R : H →L[ℂ] H) :
    State (ZMod h) →L[ℂ] State (ZMod h) :=
  ContinuousLinearMap.pi fun i => R.comp (ContinuousLinearMap.proj i)

def restrictMap (h : ℕ) [NeZero h] (R : H →L[ℂ] H) : Heat.Op h :=
  ((diagonalMap h R).comp (plane h).subtypeL).codRestrict (plane h) (by
    intro x
    change ∑ i, R (x.val i) = 0
    rw [← map_sum,show ∑ i, x.val i = 0 from x.property,map_zero])

def remove (h : ℕ) [NeZero h] (f : State (ZMod h)) : plane h :=
  ∑ i, Heat.column i (f i)

theorem remove_commute (f : State (ZMod h)) (R : H →L[ℂ] H) :
    restrictMap h R (remove h f) = remove h (diagonalMap h R f) := by
  rw [remove,remove,map_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  apply Subtype.ext
  funext j
  change R ((Pi.single i (f i) : State (ZMod h)) j -
      (Pi.single (0 : ZMod h) (f i) : State (ZMod h)) j) =
    (Pi.single i (R (f i)) : State (ZMod h)) j -
      (Pi.single (0 : ZMod h) (R (f i)) : State (ZMod h)) j
  simp [Pi.single_apply,map_sub,apply_ite R]

theorem dense_restriction (h : ℕ) [NeZero h] (d : DenseRange R) :
    DenseRange (restrictMap h R) := by
  have p : Function.Surjective (remove h) := fun x =>
    ⟨x.val,Subtype.ext (Heat.reassemble x.val x.property)⟩
  have c : Continuous (remove h) :=
    continuous_finsetSum _ fun i _ => (Heat.column i).continuous.comp (continuous_apply i)
  have e : DenseRange (diagonalMap h R) :=
    DenseRange.piMap (f := fun _ : ZMod h => (R : H → H)) (fun _ => d)
  refine Dense.mono ?_ (p.denseRange.comp e c)
  rintro _ ⟨x,rfl⟩
  exact ⟨remove h x,remove_commute x R⟩

theorem laplacian (h : ℕ) [NeZero h] (s : ℝ) (hs : 0 < s) :
    ∃ R : Heat.Op h, Heat.Resolves (0 : Heat.Potential h) (-(s:ℂ)) R ∧
      Function.Injective R ∧ DenseRange R ∧ ‖R‖ ≤ s⁻¹ := by
  obtain ⟨R,r,b⟩ := scalar_resolvent hs
  refine ⟨restrictMap h R,?_,?_,dense_restriction h r.dense,?_⟩
  · intro u f
    exact (r.graph u.val f.val).trans (show (restrictMap h R f).val = u.val ↔
      restrictMap h R f = u from Subtype.val_injective.eq_iff)
  · intro f g e
    apply Subtype.ext
    funext i
    exact r.injective (congrFun (congrArg Subtype.val e) i)
  refine ContinuousLinearMap.opNorm_le_bound _ (by positivity) fun x => ?_
  change ‖(fun i => R (x.val i))‖ ≤ s⁻¹ * ‖x.val‖
  rw [pi_norm_le_iff_of_nonneg (by positivity)]
  exact fun i => (R.le_opNorm _).trans
    (mul_le_mul b (norm_le_pi_norm x.val i) (norm_nonneg _) (by positivity))

end Toda.Generation
