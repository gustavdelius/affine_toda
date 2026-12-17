module

public import TodaSheet.WeightRead
public import TodaSheet.WeightPack

@[expose] public section
noncomputable section
namespace Toda.Weight
open Filter MeasureTheory Toda.WeakDomain Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} {a : ZMod h} {m : ℝ} {ξ : ℂ}

variable [NeZero h]

theorem maps (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) :
    ∃ (L : State (ZMod h) →L[ℂ] Aux m a) (B : Aux m a →L[ℂ] State (ZMod h)),
      (∀ f (i : Fin h), ∀ᵐ x : ℝ, L f (x,i) = f (ZMod.finEquiv h i) x) ∧
      (∀ g i, ∀ᵐ x : ℝ, B g i x =
        ∑ j : Fin h, Physical.delta m a ξ i (ZMod.finEquiv h j) x * g (x,j)) := by
  have hd := particle_positive ha hm
  obtain ⟨L,l⟩ := pack hd
  obtain ⟨C,hC,b⟩ := Physical.full_bound hm ha reg
  have c (i j : ZMod h) : Continuous (Physical.delta m a ξ i j) :=
    ((Physical.potential hm ha reg).cont i j).sub continuous_const
  choose T t using fun i (j : Fin h) =>
    read hd (c i (ZMod.finEquiv h j)) hC (b i (ZMod.finEquiv h j)) j
  refine ⟨L,ContinuousLinearMap.pi (fun i => ∑ j, T i j),l,?_⟩
  intro g i
  change ∀ᵐ x : ℝ, (∑ j, T i j) g x = _
  have e : (∑ j, T i j) g = ∑ j, T i j g := map_sum (ContinuousLinearMap.apply ℂ H g) (T i) Finset.univ
  rw [e]
  refine (Lp.coeFn_fun_finsetSum Finset.univ (fun j => T i j g)).trans ?_
  filter_upwards [ae_all_iff.mpr (fun j => t i j g)] with x e
  exact Finset.sum_congr rfl fun j _ => e j

end Toda.Weight
