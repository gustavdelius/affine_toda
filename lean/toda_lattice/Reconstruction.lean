import ReflectedLimit
import GramSpan
open Real Filter Topology MeasureTheory Finset Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} {R J : Type} [Fintype R] [Fintype J] {M N : ℕ}

open Gram Toda.Cluster

variable [Fact (0 < P)]
theorem symmetry (L : ℝ) (g : GasData J R 0) (X : ℕ → Word P R) (i j : ℕ) :
    correlator L g (X i) (X j) = correlator L g (X j) (X i) :=
  correlator_symm L g (X j) (X i)

abbrev kernel (L : ℝ) (g : GasData J R 0) (X : ℕ → Word P R) : Kernel :=
  fun i j => correlator L g (X i) (X j)

theorem separates {K : Kernel} (h : ∀ i j, K i j = K j i) (x : Space) (hx : x ∈ space h)
    (hz : ∀ i, inner ℂ (state h i) (fundamental K x) = 0) : x = 0 := by
  let y := fundamental K x
  have hy : y ∈ space h := invariant h hx
  have hu : generated h ≤ (innerSL ℂ y).ker := by
    apply Submodule.span_le.mpr
    rintro _ ⟨i,rfl⟩
    change inner ℂ y (state h i) = 0
    rw [← inner_conj_symm,hz,map_zero]
  have hh : space h ≤ (innerSL ℂ y).ker :=
    (generated h).topologicalClosure_minimal hu (innerSL ℂ y).isClosed_ker
  have h0 : inner ℂ y y = 0 := hh hy
  exact (fundamental K).injective ((inner_self_eq_zero.mp h0).trans (map_zero _).symm)

/-- The closed span of the states is the state space. Its diagonal
fundamental symmetry preserves it and the reflected pairings separate it. -/
theorem reconstruct (L : ℝ) (g : GasData J R 0) (X : ℕ → Word P R) :
    ∃ (v : ℕ → Space) (S : Space →ₗᵢ[ℂ] Space),
    let H := (Submodule.span ℂ (Set.range v)).topologicalClosure
    Function.Involutive S ∧ (∀ x ∈ H, S x ∈ H) ∧
    (∀ i j, inner ℂ (v i) (S (v j)) = (correlator L g (X i) (X j) : ℂ)) ∧
    (∀ x ∈ H, (∀ i, inner ℂ (v i) (S x) = 0) → x = 0) := by
  let K := kernel L g X
  have h : ∀ i j, K i j = K j i := symmetry L g X
  exact ⟨state h,fundamental K,fundamental_inv K,fun _ hx => invariant h hx,
    gram h,separates h⟩

/-- Only the pairing converges here. The varying lattice Hilbert spaces
are not identified with a common underlying space. -/
theorem reconstruct_limit [DecidableEq R] {a : ℕ → ℝ} {T W : ℕ → ℕ}
    (ha : ∀ k, 0 < a k) (ht : ∀ k, ((T k:ℝ)+1)*a k = P)
    (hw : ∀ k, ((W k:ℝ)+2)*a k = L) (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (α : J → Field R) (β z : ℝ) (n : J → ℝ)
    (hZ : 0 < z) (hn : ∀ j, 0 < n j) (hα : ∀ j, ‖α j‖^2 ≤ 2)
    (edge : ∃ i j, ⟪α i, α j⟫ ≤ -1)
    (hb : 0 < β^2) (hu : β^2 < uv α) (X : ℕ → Word P R)
    (he : ∀ i j, admissible α (join (X i).charge (X j).charge) β)
    (hv : ∀ i j, Function.Injective (positions (X i) (X j)))
    (hi : ∀ i j l, interiorPoint L (positions (X i) (X j) l)) :
    let g := background α β z n hZ hn
    let Y := scale β ∘ X
    let b := fun k => square (ha k) (ht k) (hw k)
    ∃ (v : ℕ → Space) (S : Space →ₗᵢ[ℂ] Space),
    let H := (Submodule.span ℂ (Set.range v)).topologicalClosure
    Function.Involutive S ∧ (∀ x ∈ H, S x ∈ H) ∧
    (∀ x ∈ H, (∀ i, inner ℂ (v i) (S x) = 0) → x = 0) ∧
    ∀ i j, inner ℂ (v i) (S (v j)) = (correlator L g (Y i) (Y j) : ℂ) ∧
      Tendsto (fun k => wickRatio (b k) (data g (Y i) (Y j)) (positions (X i) (X j)))
        atTop (𝓝 (inner ℂ (v i) (S (v j)))) := by
  intro g Y b
  obtain ⟨v,S,hs,hv',hg,hsep⟩ := reconstruct L g Y
  refine ⟨v,S,hs,hv',hsep,fun i j => ⟨hg i j,?_⟩⟩
  rw [hg]
  exact (reflected_limit ha ht hw hz hL α β z n hZ hn hα edge hb hu (X i) (X j)
    (he i j) (hv i j) (hi i j)).2

end Toda.OS
