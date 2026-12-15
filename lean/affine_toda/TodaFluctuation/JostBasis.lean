module

public import TodaProof.Contraction
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-! Transport classical square-integrable solutions and the incoming
dimension bound through a constant change of coordinates. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Filter Topology Toda.Domain Toda.Spectrum MeasureTheory

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ}
    {P Q : Matrix ι ι ℂ} {f : FieldVec ι}

def conjugate (Q P : Matrix ι ι ℂ) (V : ℝ → ι → ι → ℂ) (x : ℝ) (i j : ι) :=
  (Q * Matrix.of (V x) * P) i j

theorem conjugate_limit (Q P : Matrix ι ι ℂ) {s : Filter ℝ}
    (h : ∀ i j, ∃ a : ℂ, Tendsto (fun x => V x i j) s (𝓝 a)) :
    ∀ i j, ∃ a : ℂ, Tendsto (fun x => conjugate Q P V x i j) s (𝓝 a) := by
  choose a ha using h
  intro i j
  refine ⟨conjugate Q P (fun _ => a) 0 i j,?_⟩
  simp only [conjugate,Matrix.mul_apply,Matrix.of_apply]
  exact tendsto_finsetSum _ fun t _ => (tendsto_finsetSum _ fun r _ =>
    (ha r t).const_mul (Q i r)).mul_const (P t j)

theorem conjugate_potential (Q P : Matrix ι ι ℂ) (pV : Potential V) :
    Potential (conjugate Q P V) := by
  refine ⟨fun i j => ?_,conjugate_limit Q P pV.left,conjugate_limit Q P pV.right⟩
  simp only [conjugate,Matrix.mul_apply,Matrix.of_apply]
  exact continuous_finsetSum _ fun t _ => (continuous_finsetSum _ fun r _ =>
    (pV.cont r t).const_mul (Q i r)).mul_const (P t j)

def coords (Q : Matrix ι ι ℂ) : Module.End ℂ (FieldVec ι) where
  toFun f i x := Q.mulVec (fun j => f j x) i
  map_add' f g := by
    funext i x
    exact congrFun (Q.mulVec_add (fun j => f j x) (fun j => g j x)) i
  map_smul' a f := by
    funext i x
    exact congrFun (Q.mulVec_smul a (fun j => f j x)) i

theorem coords_apply (Q : Matrix ι ι ℂ) (f : FieldVec ι) (i : ι) (x : ℝ) :
    coords Q f i x = ∑ j, Q i j * f j x := rfl

private theorem differential (Q : Matrix ι ι ℂ) (h : ∀ i, Differentiable ℝ (f i)) (i : ι) (x : ℝ) :
    HasDerivAt (coords Q f i) (coords Q (fun j => deriv (f j)) i x) x :=
  HasDerivAt.fun_sum (u := Finset.univ) (fun j _ => ((h j x).hasDerivAt.const_mul (Q i j)))

theorem coords_twice (Q : Matrix ι ι ℂ) (hf : f ∈ twice ι) :
    coords Q f ∈ twice ι ∧ ∀ i, deriv (deriv (coords Q f i)) =
      coords Q (fun j => deriv (deriv (f j))) i := by
  have d := differential Q (fun i => (hf i).1)
  have b := differential Q (f := fun j => deriv (f j)) (fun i => (hf i).2.1)
  have e (i) : deriv (coords Q f i) = coords Q (fun j => deriv (f j)) i :=
    funext fun x => (d i x).deriv
  have t (i) : deriv (deriv (coords Q f i)) = coords Q (fun j => deriv (deriv (f j))) i := by
    rw [e]
    exact funext fun x => (b i x).deriv
  refine ⟨fun i => ⟨fun x => (d i x).differentiableAt,?_,?_⟩,t⟩
  · rw [e]
    exact fun x => (b i x).differentiableAt
  · rw [t]
    exact continuous_finsetSum _ fun j _ => (hf j).2.2.const_mul (Q i j)

theorem coords_square (Q : Matrix ι ι ℂ) (hf : f ∈ square ι leftMeasure) :
    coords Q f ∈ square ι leftMeasure :=
  fun i => memLp_finsetSum Finset.univ (f := fun j x => Q i j * f j x)
    (fun j _ => (hf j).const_mul _)

variable [DecidableEq ι]

theorem coords_injective (idn : P * Q = 1) : Function.Injective (coords Q) := by
  apply Function.LeftInverse.injective (g := coords P)
  intro g
  funext i x
  change P.mulVec (Q.mulVec (fun j => g j x)) i = _
  rw [Matrix.mulVec_mulVec,idn,Matrix.one_mulVec]

theorem coords_op (idn : P * Q = 1) (hf : f ∈ twice ι) (eq : op V z f = 0) :
    op (conjugate Q P V) z (coords Q f) = 0 := by
  funext i x
  rw [op,(coords_twice Q hf).2]
  have h : Q.mulVec (fun j => op V z f j x) = 0 := by
    rw [eq]
    exact Matrix.mulVec_zero Q
  let F := fun j => f j x
  let D := fun j => deriv (deriv (f j)) x
  let A := Matrix.of (V x)
  change Q.mulVec (A.mulVec F - z • F - D) = 0 at h
  rw [Matrix.mulVec_sub,Matrix.mulVec_sub,Matrix.mulVec_smul,Matrix.mulVec_mulVec] at h
  change ((Q * A * P).mulVec (Q.mulVec F) - z • Q.mulVec F - Q.mulVec D) i = 0
  rw [Matrix.mulVec_mulVec,Matrix.mul_assoc _ P Q,idn,Matrix.mul_one,h]
  rfl

theorem coords_bound {n : ℕ} (idn : P * Q = 1)
    (bound : LeftBound (conjugate Q P V) z n) : LeftBound V z n := by
  intro K adm
  obtain ⟨fin,dim⟩ := bound (K.map (coords Q)) (by
    rintro _ ⟨g,hg,rfl⟩
    obtain ⟨h,l,t⟩ := adm g hg
    exact ⟨(coords_twice Q h).1,coords_square Q l,coords_op idn h t⟩)
  let E := Submodule.equivMapOfInjective (coords Q) (coords_injective idn) K
  exact ⟨FiniteDimensional.of_injective E.toLinearMap E.injective,E.finrank_eq.trans_le dim⟩

end Toda.Jost
