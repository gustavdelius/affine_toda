import Words
open Real Filter Topology MeasureTheory Finset Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} {R J : Type} [Fintype R] [Fintype J] {M N : ℕ}

open Toda.Cluster

def scale (β : ℝ) (x : Word P R) : Word P R :=
  ⟨x.len,x.loc,fun i => β • x.charge i⟩

def background (α : J → Field R) (β z : ℝ) (w : J → ℝ)
    (hz : 0 < z) (hw : ∀ j, 0 < w j) : GasData J R 0 :=
  vacuum (toda α (Fin.elim0 : Fin 0 → Field R) β z w hz.le (fun i => (hw i).le))

omit [Fintype J] in
theorem external_eq (α : J → Field R) (β z : ℝ) (w : J → ℝ)
    (hz : 0 < z) (hw : ∀ j, 0 < w j) (x y : Word P R) :
    data (background α β z w hz hw) (scale β x) (scale β y) =
    toda α (join x.charge y.charge) β z w hz.le (fun i => (hw i).le) := by
  have h : join (scale β x).charge (scale β y).charge =
      fun i => β • join x.charge y.charge i := by
    funext i
    change Fin (x.len+y.len) at i
    obtain ⟨a,rfl⟩ := (finSumFinEquiv (m := x.len) (n := y.len)).surjective i
    change Sum.elim (fun j => β • x.charge j) (fun j => β • y.charge j) (finSumFinEquiv.symm (finSumFinEquiv a)) = β • Sum.elim x.charge y.charge (finSumFinEquiv.symm (finSumFinEquiv a))
    rw [Equiv.symm_apply_apply]
    cases a <;> rfl
  unfold data
  rw [h]
  rfl

variable [Fact (0 < P)]
theorem reflected_limit [DecidableEq R] {a : ℕ → ℝ} {T W : ℕ → ℕ}
    (ha : ∀ k, 0 < a k) (ht : ∀ k, ((T k:ℝ)+1)*a k = P)
    (hw : ∀ k, ((W k:ℝ)+2)*a k = L) (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (α : J → Field R) (β z : ℝ) (n : J → ℝ)
    (hZ : 0 < z) (hn : ∀ j, 0 < n j) (hα : ∀ j, ‖α j‖^2 ≤ 2)
    (edge : ∃ i j, ⟪α i, α j⟫ ≤ -1)
    (hb : 0 < β^2) (hu : β^2 < uv α) (x y : Word P R)
    (he : admissible α (join x.charge y.charge) β)
    (hv : Function.Injective (positions x y)) (hi : ∀ i, interiorPoint L (positions x y i)) :
    let g := background α β z n hZ hn
    let b := fun k => square (ha k) (ht k) (hw k)
    0 < correlator L g (scale β x) (scale β y) ∧
    Tendsto (fun k => wickRatio (b k) (data g (scale β x) (scale β y)) (positions x y))
      atTop (𝓝 (correlator L g (scale β x) (scale β y) : ℂ)) := by
  intro g b
  obtain ⟨_,_,h1,h2,h3⟩ := finite_volume_existence ha ht hw hz hL α _ z n hZ hn hα
    edge hb hu he (positions x y) hv hi
  unfold correlator g
  rw [external_eq]
  exact ⟨div_pos h2 (lt_of_lt_of_le zero_lt_one h1),h3⟩

end Toda.OS
