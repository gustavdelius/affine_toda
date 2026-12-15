import Dynamics
open Filter Topology Toda.NN Toda.OS.Gram Toda.Cylinder Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P : ℝ} {R J : Type} [Fintype R] [Fintype J] [Fact (0 < P)]
variable (L : ℝ) (g : GasData J R 0) (X : ℕ → Word P R)

def emptyWord (P : ℝ) (R : Type) : Word P R := ⟨0,Fin.elim0,Fin.elim0⟩

omit [Fintype R] [Fact (0 < P)] in
theorem fixed (t : AddCircle P) : translate t (emptyWord P R) = emptyWord P R := by
  have he : shift t (Fin.elim0 : Fin 0 → Point P) = Fin.elim0 := funext fun i => Fin.elim0 (show Fin 0 from i)
  simp only [translate,emptyWord,he]

theorem normalized (hz : 0 < correlator L g (emptyWord P R) (emptyWord P R)) :
    correlator L g (emptyWord P R) (emptyWord P R) = 1 := by
  let x := emptyWord P R
  have he : data g x x = g := by
    cases g with
    | mk a b c d =>
      have he' : join x.charge x.charge = d := funext fun i => Fin.elim0 (show Fin 0 from i)
      simp only [data,he']
      rfl
  have hp : positions x x = (Fin.elim0 : Fin 0 → Point P) := funext fun i => Fin.elim0 (show Fin 0 from i)
  change 0 < correlator L g x x at hz
  change correlator L g x x = 1
  unfold correlator at *
  rw [he,hp] at hz ⊢
  exact div_self (fun h0 => by rw [h0,zero_div] at hz; exact lt_irrefl _ hz)

/-- A right derivative along a mesh. No domain or consistency assumption
on linear combinations of the states is needed. -/
theorem generator (a : ℕ → ℝ) (f : ℕ → ℕ → ℕ)
    (hf : ∀ i, ∀ᶠ m in atTop, X (f m i) = translate (a m : AddCircle P) (X i))
    (hc : ∀ i, CauchySeq fun m => quotient L g X (a m) (f m) i) :
    ∃ d A, implements (K := kernel L g X) (symmetry L g X) d A ∧
      (∀ i, Tendsto (fun m => quotient L g X (a m) (f m) i) atTop (𝓝 (d i))) ∧
      ∀ i, X i = emptyWord P R → (vector L g X i,0) ∈ A.graph := by
  let h : ∀ i j, kernel L g X i j = kernel L g X j i := symmetry L g X
  choose d hd using fun i => cauchySeq_tendsto_of_complete (hc i)
  have hm (i : ℕ) : d i ∈ space h := by
    apply (generated h).isClosed_topologicalClosure.mem_of_tendsto (hd i)
    exact Eventually.of_forall fun m => (space h).smul_mem _
      ((space h).sub_mem (vector_mem L g X i) (vector_mem L g X (f m i)))
  have hb (i j : ℕ) : inner ℂ (state h i) (fundamental (kernel L g X) (d j)) =
      inner ℂ (d i) (fundamental (kernel L g X) (state h j)) := by
    have ht := (fundamental (kernel L g X)).continuous.continuousAt.tendsto.comp (hd j)
    refine tendsto_nhds_unique_of_eventuallyEq
      ((tendsto_const_nhds (x := state h i)).inner ht)
      ((hd i).inner (tendsto_const_nhds (x := fundamental (kernel L g X) (state h j)))) ?_
    filter_upwards [hf i,hf j] with m hi hj
    exact quotient_balance L g X (a m) (f m) i j hi hj
  obtain ⟨A,hA⟩ := closed_operator h d hm hb
  refine ⟨d,A,hA,hd,?_⟩
  intro i hi
  have he : d i = 0 := by
    refine tendsto_nhds_unique_of_eventuallyEq (hd i) tendsto_const_nhds ?_
    filter_upwards [hf i] with m hh
    rw [hi,fixed,← hi] at hh
    rw [quotient,vector_eq L g X hh,sub_self,smul_zero]
  rw [← he]
  exact hA.2.2.2.1 i

end Toda.OS
