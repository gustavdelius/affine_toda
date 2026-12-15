module

public import TodaAnalysis.Domain
public import TodaSpectral.RootSpace
public import Mathlib.LinearAlgebra.Basis.VectorSpace

/-! Model the differential expression by a linear extension off its classical
domain. Only iterates on the domain enter the result. -/
@[expose] public section
noncomputable section
namespace Toda.Spectrum
open Toda.Domain MeasureTheory

variable {ι : Type*}

def twice (ι : Type*) : Submodule ℂ (FieldVec ι) where
  carrier := {f | ∀ i, Differentiable ℝ (f i) ∧ Differentiable ℝ (deriv (f i)) ∧
    Continuous (deriv (deriv (f i)))}
  zero_mem' := by
    intro i
    simp
    exact continuous_const
  add_mem' := by
    intro f g hf hg i
    obtain ⟨a,b,c⟩ := hf i
    obtain ⟨u,v,w⟩ := hg i
    have e : deriv ((f+g) i) = deriv (f i) + deriv (g i) :=
      funext fun x => deriv_add (a x) (u x)
    rw [e, show deriv (deriv (f i) + deriv (g i)) = deriv (deriv (f i)) +
      deriv (deriv (g i)) from funext fun x => deriv_add (b x) (v x)]
    exact ⟨a.add u, b.add v, c.add w⟩
  smul_mem' := by
    intro r f hf i
    obtain ⟨a,b,c⟩ := hf i
    have e : deriv ((r • f) i) = r • deriv (f i) :=
      funext fun x => deriv_const_smul r (a x)
    rw [e, show deriv (r • deriv (f i)) = r • deriv (deriv (f i))
      from funext fun x => deriv_const_smul r (b x)]
    exact ⟨a.const_smul r, b.const_smul r, c.const_smul r⟩

def square (ι : Type*) (μ : Measure ℝ) : Submodule ℂ (FieldVec ι) where
  carrier := {f | ∀ i, MemLp (f i) 2 μ}
  zero_mem' := fun _ => MemLp.zero
  add_mem' := fun h k i => (h i).add (k i)
  smul_mem' := fun r _ h i => (h i).const_smul r

variable [Fintype ι] (V : ℝ → ι → ι → ℂ) (z : ℂ)

def action : twice ι →ₗ[ℂ] FieldVec ι where
  toFun f := op V z f.val
  map_add' f g := by
    funext i x
    have a := f.property i
    have b := g.property i
    have e : deriv ((f+g).val i) = deriv (f.val i) + deriv (g.val i) :=
      funext fun y => deriv_add (a.1 y) (b.1 y)
    rw [op, e, deriv_add (a.2.1 x) (b.2.1 x)]
    simp only [op, applyV, Submodule.coe_add,
      Pi.add_apply, mul_add, Finset.sum_add_distrib]
    ring
  map_smul' r f := by
    funext i x
    have a := f.property i
    have e : deriv ((r • f).val i) = r • deriv (f.val i) :=
      funext fun y => deriv_const_smul r (a.1 y)
    rw [op, e, deriv_const_smul r (a.2.1 x)]
    simp only [op, applyV, Submodule.coe_smul, Pi.smul_apply, smul_eq_mul,
      RingHom.id_apply, mul_sub, Finset.mul_sum]
    simp_rw [mul_left_comm r]

theorem extension : ∃ T : Module.End ℂ (FieldVec ι), ∀ f ∈ twice ι, T f = op V z f := by
  obtain ⟨T,h⟩ := (action V z).exists_extend
  exact ⟨T, fun f hf => DFunLike.congr_fun h ⟨f,hf⟩⟩

def roots : Set (FieldVec ι) :=
  {f | (∀ n : ℕ, (op V z)^[n] f ∈ twice ι ⊓ square ι volume) ∧
    ∃ n : ℕ, (op V z)^[n] f = 0}

theorem transfer (T : Module.End ℂ (FieldVec ι)) (e : ∀ f ∈ twice ι, T f = op V z f) :
    roots V z = Toda.Jordan.root T (twice ι ⊓ square ι volume) := by
  ext f
  constructor
  · rintro ⟨h,n,hn⟩
    have he (j : ℕ) : (T^j) f = (op V z)^[j] f := by
      induction j with
      | zero => rfl
      | succ j ih => rw [pow_succ', mul_apply_eq_comp, ih, e _ (h j).1,
          Function.iterate_succ_apply']
    exact ⟨fun j => (he j).symm ▸ h j, n, (he n).trans hn⟩
  · rintro ⟨h,n,hn⟩
    have he (j : ℕ) : (op V z)^[j] f = (T^j) f := by
      induction j with
      | zero => rfl
      | succ j ih => rw [pow_succ', mul_apply_eq_comp, Function.iterate_succ_apply',
          ih, e _ (h j).1]
    exact ⟨fun j => (he j).symm ▸ h j, n, (he n).trans hn⟩

end Toda.Spectrum
