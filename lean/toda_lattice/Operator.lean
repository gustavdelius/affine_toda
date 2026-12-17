import Reconstruction
import Mathlib.Topology.Algebra.Module.LinearPMap
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.OS.Gram

variable {K : Kernel} (h : ∀ i j, K i j = K j i)

def balanced (K : Kernel) (x y : Space × Space) : Prop :=
  inner ℂ x.1 (fundamental K y.2) = inner ℂ x.2 (fundamental K y.1)

def pairs (h : ∀ i j, K i j = K j i) (d : ℕ → Space) :=
  Submodule.span ℂ (Set.range fun i => (state h i, d i))

theorem span_balance (d : ℕ → Space)
    (hb : ∀ i j, inner ℂ (state h i) (fundamental K (d j)) =
      inner ℂ (d i) (fundamental K (state h j)))
    {x y : Space × Space} (hx : x ∈ pairs h d) (hy : y ∈ pairs h d) : balanced K x y := by
  unfold pairs at hx hy
  refine Submodule.span_induction₂ (p := fun a b _ _ => balanced K a b)
    ?_ ?_ ?_ ?_ ?_ ?_ ?_ hx hy
  · rintro _ _ ⟨i,rfl⟩ ⟨j,rfl⟩
    exact hb i j
  · intros; simp [balanced]
  · intros; simp [balanced]
  · intro a b c _ _ _ h₁ h₂
    unfold balanced at *
    simp only [Prod.fst_add,Prod.snd_add,inner_add_left,h₁,h₂]
  · intro a b c _ _ _ h₁ h₂
    unfold balanced at *
    simp only [Prod.fst_add,Prod.snd_add,map_add,inner_add_right,h₁,h₂]
  · intro r a b _ _ h₁
    unfold balanced at *
    simp only [Prod.smul_fst,Prod.smul_snd,inner_smul_left,h₁]
  · intro r a b _ _ h₁
    unfold balanced at *
    simp only [Prod.smul_fst,Prod.smul_snd,map_smul,inner_smul_right,h₁]

theorem closure_balance (d : ℕ → Space)
    (hb : ∀ i j, inner ℂ (state h i) (fundamental K (d j)) =
      inner ℂ (d i) (fundamental K (state h j)))
    {x y : Space × Space} (hx : x ∈ (pairs h d).topologicalClosure)
    (hy : y ∈ (pairs h d).topologicalClosure) : balanced K x y := by
  have hc : IsClosed {u | balanced K u y} := by
    unfold balanced; apply isClosed_eq <;> fun_prop
  refine closure_minimal (s := (pairs h d : Set (Space × Space))) ?_ hc hx
  intro u hu
  have hc' : IsClosed {v | balanced K u v} := by
    unfold balanced; apply isClosed_eq <;> fun_prop
  exact closure_minimal (s := (pairs h d : Set (Space × Space)))
    (fun _ hv => span_balance h d hb hu hv) hc' hy

def implements (h : ∀ i j, K i j = K j i) (d : ℕ → Space) (A : Space →ₗ.[ℂ] Space) : Prop :=
  A.IsClosed ∧ A.domain.topologicalClosure = space h ∧
  (∀ x ∈ A.graph, x.2 ∈ space h) ∧ (∀ i, (state h i,d i) ∈ A.graph) ∧
  (∀ x ∈ A.graph, ∀ y ∈ A.graph, balanced K x y)

/-- Balance on the generators forces the closed span of the pairs to be a graph. -/
theorem closed_operator (d : ℕ → Space) (hd : ∀ i, d i ∈ space h)
    (hb : ∀ i j, inner ℂ (state h i) (fundamental K (d j)) =
      inner ℂ (d i) (fundamental K (state h j))) :
    ∃ A, implements h d A := by
  let G := (pairs h d).topologicalClosure
  have hm (i : ℕ) : (state h i,d i) ∈ G :=
    (pairs h d).le_topologicalClosure (Submodule.subset_span ⟨i,rfl⟩)
  have hh : pairs h d ≤ (space h).prod (space h) := by
    apply Submodule.span_le.mpr
    rintro _ ⟨i,rfl⟩
    exact ⟨(generated h).le_topologicalClosure (state_mem h i),hd i⟩
  have hc : IsClosed (space h : Set Space) := (generated h).isClosed_topologicalClosure
  have hg : G ≤ (space h).prod (space h) :=
    (pairs h d).topologicalClosure_minimal hh (hc.prod hc)
  have hz : ∀ x ∈ G, x.1 = 0 → x.2 = 0 := by
    intro x hx hx0
    apply Toda.OS.separates h x.2 (hg hx).2
    intro i
    have hh' := closure_balance h d hb (hm i) hx
    simpa [balanced,hx0] using hh'
  have he := G.toLinearPMap_graph_eq hz
  refine ⟨G.toLinearPMap,?_⟩
  unfold implements LinearPMap.IsClosed
  rw [he]
  refine ⟨(pairs h d).isClosed_topologicalClosure,?_,fun _ hx => (hg hx).2,hm,
    fun _ hx _ hy => closure_balance h d hb hx hy⟩
  apply le_antisymm
  · refine G.toLinearPMap.domain.topologicalClosure_minimal ?_ hc
    rintro _ ⟨x,hx,rfl⟩
    exact (hg hx).1
  · refine (generated h).topologicalClosure_minimal ?_ G.toLinearPMap.domain.isClosed_topologicalClosure
    apply Submodule.span_le.mpr
    rintro _ ⟨i,rfl⟩
    exact G.toLinearPMap.domain.le_topologicalClosure ⟨_,hm i,rfl⟩

end Toda.OS.Gram
