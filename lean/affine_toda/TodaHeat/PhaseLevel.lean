module

public import TodaHeat.Levels
public import TodaHeat.PhaseProduct

/-! The continuum term of an equal-mass level uses the full product
of cyclic transmission factors. Charge conjugation preserves that level. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open MeasureTheory Set
open Toda.Classical (particleMass conjugate_mass)
open Toda.Cyclic (κ pole transmission)
open Toda.CyclicLimit (Particle)
variable {h : ℕ} [NeZero h] {t : ℝ}

def channels (h : ℕ) [NeZero h] (m M : ℝ) : Finset (Particle h) :=
  Finset.univ.filter (fun i : Particle h => particleMass m i.val = M)

def masses (h : ℕ) [NeZero h] (m : ℝ) : Finset ℝ :=
  Finset.univ.image (fun i : Particle h => particleMass m i.val)

def wellC (a : ℝ) (k : ℂ) : ℂ := (Complex.I * k - a) / (Complex.I * k + a)

def levelC (m : ℝ) (a : ZMod h) (M : ℝ) (k : ℂ) : ℂ :=
  ∏ i ∈ channels h m M, transmission m a i.val k

theorem levelC_eq (m : ℝ) (a : ZMod h) (M : ℝ) :
    levelC m a M = fun k => ∏ i ∈ channels h m M, wellC (κ m a i.val) k := by
  funext k
  unfold levelC transmission wellC
  rw [Finset.prod_div_distrib,Finset.prod_div_distrib]
  congr 1
  refine Finset.prod_equiv (Heat.bar h) ?_ ?_
  · intro i
    simp only [channels,Finset.mem_filter,Finset.mem_univ,true_and]
    change particleMass m i.val = M ↔ particleMass m (-i.val) = M
    rw [conjugate_mass]
  · intro i _
    change Complex.I * k - pole m a i.val = Complex.I * k + κ m a (-i.val)
    rw [Cyclic.conjugate_zero m a i.val i.property,Complex.ofReal_neg,sub_eq_add_neg]

def level (m : ℝ) (a : ZMod h) (M k : ℝ) : ℂ := levelC m a M k

theorem level_eq (m : ℝ) (a : ZMod h) (M : ℝ) :
    level m a M = fun k => ∏ i ∈ channels h m M, well (κ m a i.val) k :=
  funext fun k => congrFun (levelC_eq m a M) (k:ℂ)

theorem level_formula (m : ℝ) (a : ZMod h) (M : ℝ) (ht : 0 < t) :
    IntegrableOn (continuum M t (level m a M)) (Ioi 0) ∧
    (↑(∑ i ∈ channels h m M, atom M (κ m a i.val) t) : ℂ) +
      (∫ k in Ioi (0:ℝ), continuum M t (level m a M) k) =
      (↑(∑ i ∈ channels h m M, Gauss.term M (κ m a i.val) t) : ℂ) := by
  rw [level_eq]
  exact product M (channels h m M) (fun i => κ m a i.val) ht

theorem levels_formula (m : ℝ) (a : ZMod h) (ht : 0 < t) :
    (∑ M ∈ masses h m, ((↑(∑ i ∈ channels h m M, atom M (κ m a i.val) t) : ℂ) +
      (∫ k in Ioi (0:ℝ), continuum M t (level m a M) k))) =
    (↑(∑ i : Particle h, Gauss.term (particleMass m i.val) (κ m a i.val) t) : ℂ) := by
  have eq (M : ℝ) :
      (↑(∑ i ∈ channels h m M, atom M (κ m a i.val) t) : ℂ) +
        (∫ k in Ioi (0:ℝ), continuum M t (level m a M) k) =
      (↑(∑ i ∈ channels h m M, Gauss.term (particleMass m i.val) (κ m a i.val) t) : ℂ) := by
    rw [(level_formula m a M ht).2]
    refine congrArg Complex.ofReal (Finset.sum_congr rfl fun i hi => ?_)
    rw [(Finset.mem_filter.mp hi).2]
  rw [Finset.sum_congr rfl (fun M _ => eq M),← Complex.ofReal_sum]
  refine congrArg Complex.ofReal (Finset.sum_fiberwise_of_maps_to
    (g := fun i : Particle h => particleMass m i.val) ?_ _)
  exact fun i hi => Finset.mem_image_of_mem _ hi

end Toda.Phase
