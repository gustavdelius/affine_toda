module

public import TodaProof.WeakRoots
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-! Constant changes of coordinates for classical solutions on the left. -/
@[expose] public section
noncomputable section
namespace Toda.Modal
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.Control Matrix
variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ}

def mix (A : Matrix ι ι ℂ) (f : FieldVec ι) : FieldVec ι :=
  fun i x => ∑ j, A i j * f j x

def change (A B : Matrix ι ι ℂ) (V : ℝ → ι → ι → ℂ) (x : ℝ) (i j : ι) :=
  (A * Matrix.of (V x) * B) i j

theorem decay (A B : Matrix ι ι ℂ) {l : Filter ℝ} (h : ∀ i j, ∃ b, Tendsto
    (fun x => V x i j) l (𝓝 b)) (i j : ι) :
    ∃ b, Tendsto (fun x => change A B V x i j) l (𝓝 b) := by
  choose lim t using h
  exact ⟨_,tendsto_finsetSum Finset.univ fun k _ =>
    (tendsto_finsetSum Finset.univ fun r _ =>
      (t r k).const_mul (A i r)).mul_const (B k j)⟩

theorem potential (A B : Matrix ι ι ℂ) (p : Potential V) : Potential (change A B V) := by
  refine ⟨fun i j => ?_,decay A B p.left,decay A B p.right⟩
  exact continuous_finsetSum _ fun k _ =>
    (continuous_finsetSum _ fun r _ => (p.cont r k).const_mul (A i r)).mul_const (B k j)

theorem derivatives (A : Matrix ι ι ℂ) (f : FieldVec ι) (d : ∀ j, Differentiable ℝ (f j))
    (i : ι) (x : ℝ) :
    HasDerivAt (mix A f i) (∑ j, A i j * deriv (f j) x) x :=
  HasDerivAt.fun_sum (u := Finset.univ) fun j _ => ((d j x).hasDerivAt.const_mul (A i j))

theorem regular (A : Matrix ι ι ℂ) {f : FieldVec ι} (h : f ∈ twice ι) (i : ι) :
    Differentiable ℝ (mix A f i) ∧ Differentiable ℝ (deriv (mix A f i)) ∧
    Continuous (deriv (deriv (mix A f i))) ∧
    ∀ x, deriv (deriv (mix A f i)) x = ∑ j, A i j * deriv (deriv (f j)) x := by
  have e := derivatives A f (fun j => (h j).1) i
  refine ⟨fun x => (e x).differentiableAt,?_⟩
  have f1 : deriv (mix A f i) = mix A (fun j => deriv (f j)) i := funext fun x => (e x).deriv
  rw [f1]
  have g := derivatives A (fun j => deriv (f j)) (fun j => (h j).2.1) i
  refine ⟨fun x => (g x).differentiableAt,?_,fun x => (g x).deriv⟩
  rw [funext fun x => (g x).deriv]
  exact continuous_finsetSum _ fun j _ => (h j).2.2.const_mul (A i j)

theorem left (A : Matrix ι ι ℂ) {f : FieldVec ι} (h : f ∈ square ι leftMeasure) :
    mix A f ∈ square ι leftMeasure := by
  intro i
  exact memLp_finsetSum (f := fun j x => A i j * f j x) Finset.univ fun j _ => (h j).const_smul (A i j)

end Toda.Modal
