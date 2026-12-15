module

public import TodaDet.Canonical

/-! Define det(I+A) using only A and a basis of its Hilbert space.
The definition is used when the finite sections have a limit. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    {ι β : Type} {u v : ι → E} {A : E →L[ℂ] E} {d : ℂ}

def detOneAdd (A : E →L[ℂ] E) :=
  limUnder atTop (sectionDet A (exists_hilbertBasis ℂ E).choose_spec.choose)

variable [SecondCountableTopology E]

omit [CompleteSpace E] in
theorem basis_countable (e : HilbertBasis β ℂ E) : Countable β := by
  refine Pairwise.countable_of_isOpen_disjoint (s := fun i => Metric.ball (e i) (1/2))
    ?_ (fun _ => Metric.isOpen_ball) (fun _ => Metric.nonempty_ball.mpr (by norm_num))
  intro i j h
  apply Metric.ball_disjoint_ball
  apply le_of_sq_le_sq _ dist_nonneg
  rw [dist_eq_norm,norm_sub_sq (𝕜 := ℂ),e.orthonormal.1 i,e.orthonormal.1 j,e.orthonormal.2 h]
  norm_num

theorem NuclearLimit.det (a : NuclearLimit A d) : detOneAdd A = d := by
  let e := (exists_hilbertBasis ℂ E).choose_spec.choose
  have := basis_countable e
  exact (a.sections e).limUnder_eq

theorem NuclearLimit.unique {d' : ℂ} (a : NuclearLimit A d) (b : NuclearLimit A d') :
    d = d' := a.det.symm.trans b.det

theorem NuclearLimit.basis (a : NuclearLimit A d) (e : HilbertBasis β ℂ E) :
    Tendsto (sectionDet A e) atTop (𝓝 (detOneAdd A)) := by
  have := basis_countable e
  rw [a.det]
  exact a.sections e

end Toda.Det
