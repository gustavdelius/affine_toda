module

public import TodaContinuum.PhysicalScalar
public import TodaContinuum.PhysicalPlane
public import TodaContinuum.Physical

/-! Every weak generalized eigenvector is physical. This uses neither
a channel basis nor any restriction on the location of the energy. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Toda.Classical Toda.Cyclic Toda.Probe Complex Filter Topology
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

open MeasureTheory Toda.Domain Toda.Spectrum Toda.WeakDomain
variable {z c : ℂ} {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ}

theorem total_equation (col : ∀ j x, ∑ i, V x i j = c) {f : FieldVec ι}
    (e : ∀ x, ∑ i, op V z f i x = 0) (x : ℝ) :
    ∑ i, deriv (deriv (f i)) x = -(z-c) * ∑ i, f i x := by
  have p : ∑ i, applyV V f i x = c * ∑ i, f i x := by
    unfold applyV
    rw [Finset.sum_comm]
    simp only [← Finset.sum_mul,col,Finset.mul_sum]
  have v := e x
  simp only [op,Finset.sum_sub_distrib,p,← Finset.mul_sum] at v
  linear_combination -v

theorem physical_step (p : Potential V) (col : ∀ j x, ∑ i, V x i j = c)
    {f : FieldVec ι} (d : f ∈ admissible ι)
    (q : op V z f ∈ admissible ι)
    (e : ∀ x, ∑ i, op V z f i x = 0) (x : ℝ) :
    ∑ i, f i x = 0 := by
  have dom := graph_domain p z (f := f) (fun i => (d.1 i).1)
    (fun i => (d.1 i).2.1) (fun i => (d.1 i).2.2) d.2 q.2
  have l : MemLp (fun y => ∑ i, f i y) 2 volume :=
    memLp_finsetSum Finset.univ (f := f) fun i _ => d.2 i
  have t : MemLp (fun y => ∑ i, deriv (f i) y) 2 volume :=
    memLp_finsetSum Finset.univ (f := fun i => deriv (f i)) fun i _ => (dom i).first
  have u := free_scalar (z := z-c) l t (fun y => HasDerivAt.fun_sum (u := Finset.univ)
    fun i _ => ((d.1 i).1 y).hasDerivAt) (fun y => by
      rw [← total_equation col e y]
      exact HasDerivAt.fun_sum (u := Finset.univ) fun i _ => ((d.1 i).2.1 y).hasDerivAt)
  exact congrFun u x

theorem classical_sum_zero (p : Potential V) (col : ∀ j x, ∑ i, V x i j = c)
    {f : FieldVec ι} (h : f ∈ roots V z) :
    ∀ x, ∑ i, f i x = 0 := by
  obtain ⟨ad,n,eq⟩ := h
  induction n generalizing f with
  | zero =>
    change f = 0 at eq
    simp [eq]
  | succ n ih =>
    rw [Function.iterate_succ_apply] at eq
    exact physical_step p col (ad 0) (ad 1)
      (ih (fun j => by rw [← Function.iterate_succ_apply]; exact ad (j+1)) eq)

theorem root_total (p : Potential V) (col : ∀ j x, ∑ i, V x i j = c)
    {u : State ι} (hu : u ∈ rootSpace V z) : ∑ i, u i = 0 := by
  rw [equivalence p] at hu
  obtain ⟨f,e,rfl⟩ := hu
  apply Lp.ext
  filter_upwards [Lp.coeFn_fun_finsetSum Finset.univ (toClasses f),
    ae_all_iff.mpr (represents f),Lp.coeFn_zero ℂ 2 volume] with x hx a b
  rw [hx,b]
  simp only [a,Pi.zero_apply,classical_sum_zero p col e x]

theorem root_sum_zero (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    {u : State (ZMod h)} (hu : u ∈ rootSpace (Regular.matrix m a ξ) z) :
    ∑ i, u i = 0 :=
  root_total (potential hm ha reg) (fun j x => col_sum m a ξ x j) hu

end Toda.Physical
