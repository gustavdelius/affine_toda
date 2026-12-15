module

public import TodaResolvent.TraceLimit
public import Mathlib.Analysis.InnerProductSpace.l2Space

/-! Concrete observations on a finite product of Hilbert spaces.
The product may have the maximum norm, as in the weak graph on L². -/
@[expose] public section
noncomputable section
namespace Toda.Trace
open Filter Topology
open scoped InnerProductSpace
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {ι : Type*} [Fintype ι] [DecidableEq ι] (b : HilbertBasis ℕ ℂ H)

def probe (ι : Type*) [Fintype ι] [DecidableEq ι] (n : ℕ) :
    ((ι → H) →L[ℂ] (ι → H)) →L[ℂ] ℂ :=
  ∑ i : ι, ∑ k ∈ Finset.range n,
    ((innerSL ℂ (b k)).comp (ContinuousLinearMap.proj i)).comp
      (ContinuousLinearMap.apply ℂ (ι → H) (Pi.single i (b k)))

theorem basis_limit (u : ι → H) (l : (ι → H) →L[ℂ] ℂ) :
    Tendsto (fun n => probe b ι n (l.smulRight u)) atTop (𝓝 (l u)) := by
  let S (i : ι) := ContinuousLinearMap.single ℂ (fun _ : ι => H) i
  have e : ∑ i, S i (u i) = u := by
    funext i
    simp [Finset.sum_apply,S,Pi.single_apply]
  have t := tendsto_finsetSum Finset.univ fun i _ =>
    ((b.hasSum_repr (u i)).mapL (l.comp (S i))).tendsto_sum_nat
  simp only [ContinuousLinearMap.comp_apply] at t
  rw [show ∑ i, l (S i (u i)) = l u by rw [← map_sum,e]] at t
  apply t.congr'
  filter_upwards with n
  simp only [probe,sum_apply,ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.apply_apply,ContinuousLinearMap.smulRight_apply,
    ContinuousLinearMap.proj_apply,
    b.repr_apply_apply,map_smul,smul_eq_mul,S,ContinuousLinearMap.single_apply,mul_comm]
  rfl

def basisModel (ι : Type*) [Fintype ι] [DecidableEq ι] :
    Model (observed (probe b ι)) (ι → H) :=
  limitModel _ (basis_limit b)

end Toda.Trace
