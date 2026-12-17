module

public import TodaProduct.Estimate
public import TodaProduct.Hadamard

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

open Toda.Det Toda.Fred
variable {ι : Type} {u v : ι → E}

/-- The Gram determinants of any summable nuclear expansion converge to
the intrinsic determinant. Empty expansions are included. -/
theorem gram_limit [Countable ι] (s : Summable (fun i => ‖u i‖ * ‖v i‖))
    (t : HasSum (fun i => rankOne ℂ (u i) (v i)) A) :
    Tendsto (fun b : Finset ι =>
      (1 + Matrix.of (fun i j : b => inner ℂ (v i) (u j))).det)
      atTop (𝓝 (detOneAdd A)) := by
  cases isEmpty_or_nonempty ι with
  | inl he =>
    have e : A = 0 := t.unique (hasSum_zero.congr_fun fun i => isEmptyElim i)
    rw [e,det_zero]
    simp
  | inr ne =>
    let _ : TopologicalSpace ι := ⊥
    have : DiscreteTopology ι := ⟨rfl⟩
    let _ : MeasurableSpace ι := borel ι
    have : BorelSpace ι := ⟨rfl⟩
    obtain ⟨μ,fin,int⟩ := NuclearDet.atomic (fun i => mul_nonneg (norm_nonneg (u i))
      (norm_nonneg (v i))) s
    rw [atomic_det s t int]
    have b (i j) : ‖inner ℂ (direction (v i)) (direction (u j))‖ ≤ 1 :=
      small _ _ (direction_bound _) (direction_bound _)
    exact (SplitDet.sections int b).congr' (Eventually.of_forall fun r => (gram u v r).symm)

/-- In the Schmidt expansion each new column has norm bounded by
one plus the corresponding scaled singular value. -/
theorem schmidt_estimate [Countable ι] {σ : ι → ℝ} (p : Orthonormal ℂ u)
    (q : Orthonormal ℂ v) (r : ∀ i, 0 < σ i) (h : Summable σ)
    (t : HasSum (fun i => (σ i : ℂ) • rankOne ℂ (v i) (u i)) A)
    (z : ℂ) :
    ∃ f : Finset ι → ℂ, Tendsto f atTop (𝓝 (detOneAdd (z • A))) ∧
      ∀ s : Finset ι, ‖f s‖ ≤ ∏ i ∈ s, (1 + ‖z‖ * σ i) := by
  let x := fun i => z • ((σ i : ℂ) • v i)
  have eq (i) : ‖x i‖ = ‖z‖ * σ i := by
    simp only [x,norm_smul,q.norm_eq_one,mul_one,Complex.norm_real,Real.norm_of_nonneg (r i).le]
  have sm : Summable (fun i => ‖x i‖ * ‖u i‖) := by
    simp only [eq,p.norm_eq_one,mul_one]
    exact h.mul_left _
  have su : HasSum (fun i => rankOne ℂ (x i) (u i)) (z • A) := by
    apply (t.const_smul z).congr_fun
    intro i
    ext1 y
    simp only [x,smul_apply,rankOne_apply]
    rw [smul_comm (inner ℂ (u i) y) z,smul_comm (inner ℂ (u i) y) (σ i : ℂ)]
  refine ⟨_,gram_limit sm su,fun s => ?_⟩
  have a := orthogonal_bound (p.comp (fun i : s => i.val) Subtype.val_injective)
    (fun i : s => x i)
  simp only [eq] at a
  rw [← s.prod_coe_sort (fun i => 1 + ‖z‖ * σ i)]
  exact a

theorem coupling_minimal (h : Summable A.singularValue) : Minimal (Mult.coupling A) := by
  have ha := Schatten.singular_iff.mpr h
  obtain ⟨ι,u,v,σ,_,p,q,r,_,s,_⟩ := (Schatten.compact ha).exists_orthonormal_hasSum_rankOne
  obtain ⟨C,b⟩ := Schatten.schmidt_bound (σ := σ) ha p q s
  have sm := summable_of_sum_le (fun i => (r i).le) b
  exact minimal_limit (fun i => (r i).le) sm (schmidt_estimate p q r sm s)

end Toda.ProdDet
