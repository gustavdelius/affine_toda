import Operator
import Translation
open Filter Topology Toda.NN Toda.OS.Gram
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P : ℝ} {R J : Type} [Fintype R] [Fintype J] [Fact (0 < P)]
variable (L : ℝ) (g : GasData J R 0) (X : ℕ → Word P R)

abbrev vector := state (K := kernel L g X) (symmetry L g X)

theorem vector_mem (i : ℕ) : vector L g X i ∈ space (K := kernel L g X) (symmetry L g X) :=
  (generated _).le_topologicalClosure (state_mem _ i)

theorem vector_pair (i j : ℕ) :
    inner ℂ (vector L g X i) (fundamental (kernel L g X) (vector L g X j)) =
      (correlator L g (X i) (X j) : ℂ) := gram (symmetry L g X) i j

theorem vector_eq {i j : ℕ} (h : X i = X j) : vector L g X i = vector L g X j := by
  apply sub_eq_zero.mp
  apply separates (K := kernel L g X) (symmetry L g X) _
    ((space _).sub_mem (vector_mem L g X i) (vector_mem L g X j))
  intro k
  change inner ℂ (vector L g X k) _ = _
  rw [map_sub,inner_sub_right,vector_pair,vector_pair,h,sub_self]

theorem shift_operator (t : AddCircle P) (f : ℕ → ℕ) (hf : ∀ i, X (f i) = translate t (X i)) :
    ∃ A, implements (K := kernel L g X) (symmetry L g X) (vector L g X ∘ f) A := by
  refine closed_operator _ _ (fun i => vector_mem L g X (f i)) ?_
  intro i j
  change inner ℂ (vector L g X i) (fundamental _ (vector L g X (f j))) =
    inner ℂ (vector L g X (f i)) (fundamental _ (vector L g X j))
  rw [vector_pair,vector_pair,hf,hf,time_balance]

def quotient (a : ℝ) (f : ℕ → ℕ) (i : ℕ) : Space :=
  (a:ℂ)⁻¹ • (vector L g X i - vector L g X (f i))

theorem quotient_balance (a : ℝ) (f : ℕ → ℕ) (i j : ℕ)
    (hi : X (f i) = translate (a:AddCircle P) (X i))
    (hj : X (f j) = translate (a:AddCircle P) (X j)) :
    inner ℂ (vector L g X i) (fundamental (kernel L g X) (quotient L g X a f j)) =
    inner ℂ (quotient L g X a f i) (fundamental (kernel L g X) (vector L g X j)) := by
  simp only [quotient,map_smul,map_sub,inner_smul_right,inner_smul_left,inner_sub_right,
    inner_sub_left,vector_pair,map_inv₀,Complex.conj_ofReal,hi,hj,time_balance]

end Toda.OS
