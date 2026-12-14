import Existence
open Real Filter Topology MeasureTheory Finset Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} {R J : Type} [Fintype R] [Fintype J] {M N : ℕ}

def reverseTime (x : Point P) : Point P := (-x.1,x.2)

theorem reverse_inv : Function.Involutive (reverseTime (P := P)) := by
  intro x
  simp [reverseTime]

theorem green_reflection (L : ℝ) (x y : Point P) :
    continuumGreen L (reverseTime x) (reverseTime y) = continuumGreen L x y := by
  unfold continuumGreen
  apply congrArg (fun f : ℕ → ℝ => limUnder atTop f)
  funext k
  simp [fourierPartial,fourierTerm,reverseTime]

def reverseAll (x : Fin N → Point P) := reverseTime ∘ x

variable [Fact (0 < P)]

theorem area_reflection (P L : ℝ) [Fact (0 < P)] (N : ℕ) :
    MeasurePreserving reverseAll (area P L N) (area P L N) := by
  have h : MeasurePreserving reverseTime (cylinder P L) (cylinder P L) :=
    (Measure.measurePreserving_neg (volume : Measure (AddCircle P))).prod
      (MeasurePreserving.id (volume.restrict (Set.Ioo (0:ℝ) L)))
  exact measurePreserving_pi _ _ (f := fun _ => reverseTime) (fun _ => h)

theorem reverse_embedding (P : ℝ) [Fact (0 < P)] (N : ℕ) :
    MeasurableEmbedding (reverseAll (P := P) (N := N)) := by
  have hm : Measurable (reverseAll (P := P) (N := N)) := by
    unfold reverseAll reverseTime Function.comp
    fun_prop
  have hi : Function.Involutive (reverseAll (P := P) (N := N)) := by
    intro x; funext i; exact reverse_inv (x i)
  exact (show (Fin N → Point P) ≃ᵐ (Fin N → Point P) from
    ⟨⟨reverseAll,reverseAll,hi,hi⟩,hm,hm⟩).measurableEmbedding

omit [Fact (0 < P)] in
theorem joint_reverse (x : Fin N → Point P) (v : Fin M → Point P) (i : Labels N M) :
    Sum.elim (reverseAll x) (reverseAll v) i = reverseTime (Sum.elim x v i) := by
  cases i <;> rfl

theorem xi_reflection (g : GasData J R M) (v : Fin M → Point P) (L : ℝ) :
    Xi L (continuum g (reverseAll v) (continuumGreen L)) =
    Xi L (continuum g v (continuumGreen L)) := by
  apply tsum_congr
  intro n
  unfold Toda.NN.term
  rw [← (area_reflection P L n).integral_comp (reverse_embedding P n)
    (continuum g (reverseAll v) (continuumGreen L) n)]
  simp only [continuum,joint_reverse,green_reflection]

end Toda.OS
