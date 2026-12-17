module

public import TodaHeat.Derivative
public import TodaHeat.Gauss
public import TodaHeat.Laplace

/-! Inverse Laplace transform of the relative Fredholm trace.
Only values at positive time enter the uniqueness assertion. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Complex
open Toda.Classical (particleMass conjugate_mass)
open Toda.Cyclic (κ pole)
open Toda.CyclicLimit (Particle sheet determinant)
variable {h : ℕ} [NeZero h] {m s : ℝ} {a : ZMod h} {ξ : ℂ}

def heat (m : ℝ) (a : ZMod h) (t : ℝ) : ℂ :=
  ∑ i : Particle h, ↑(Gauss.term (particleMass m i.val) (κ m a i.val) t)

theorem continuous_heat (m : ℝ) (a : ZMod h) : Continuous (heat m a) :=
  continuous_finsetSum _ fun _ _ => continuous_ofReal.comp (Gauss.term_cont _ _)

def HasTransform (d : ℂ → ℂ) (H : ℝ → ℂ) : Prop :=
  ContinuousOn H (Set.Ioi 0) ∧ ∀ᶠ s : ℝ in atTop,
    IntegrableOn (fun t => (Real.exp (-s*t) : ℂ) * H t) (Set.Ioi 0) ∧
    (∫ t in Set.Ioi (0:ℝ), (Real.exp (-s*t) : ℂ) * H t) = -logDeriv d (-(s:ℂ))

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem laplace_heat (hs : 0 < s) :
    IntegrableOn (fun t => (Real.exp (-s*t) : ℂ) * heat m a t) (Set.Ioi 0) ∧
    (∫ t in Set.Ioi (0:ℝ), (Real.exp (-s*t) : ℂ) * heat m a t) =
      -logDeriv (determinant m a ξ) (-(s:ℂ)) := by
  have b (i : Particle h) := Gauss.laplace hs (bound m a i.val)
  unfold heat
  simp_rw [Finset.mul_sum,← ofReal_mul]
  have u (i : Particle h) (_ : i ∈ Finset.univ) := (b i).1.ofReal (𝕜 := ℂ)
  refine ⟨integrable_finsetSum _ u,?_⟩
  refine (integral_finsetSum _ u).trans ?_
  rw [transform hm ha reg hs]
  refine Finset.sum_congr rfl fun i _ => ?_
  refine (integral_ofReal (𝕜 := ℂ)).trans ?_
  rw [(b i).2]
  rfl

theorem inverse :
    HasTransform (determinant m a ξ) (heat m a) :=
  ⟨(continuous_heat _ _).continuousOn,(eventually_gt_atTop 0).mono fun _ hs =>
    laplace_heat hm ha reg hs⟩

theorem formula {H : ℝ → ℂ} (hH : HasTransform (determinant m a ξ) H) :
    Set.EqOn H (heat m a) (Set.Ioi 0) := by
  have p := inverse hm ha reg
  apply Laplace.unique hH.1 p.1
  filter_upwards [hH.2,p.2] with s f g
  exact ⟨f.1,g.1,f.2.trans g.2.symm⟩

end Toda.Heat
