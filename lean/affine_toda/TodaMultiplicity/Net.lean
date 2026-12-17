module

public import TodaMultiplicity.Multiplicity

@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

open Toda.Sector (R)
open Toda.Generation (Realizes)
open Toda.Fred
variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop} {w z : ℂ}

open Module Toda.Channel
variable [SecondCountableTopology E] [SecondCountableTopology F]
  (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A) (h : Ideals B L J w)
  (r : -z ∈ B.resolventSet)
include p q h r

/-- Arbitrarily close regular values suffice. No assumption on the singularity
of the perturbed resolvent or the order of the determinant is needed. -/
theorem frequent_count (a : ∃ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet) :
    FiniteDimensional ℂ (rootSpace A z) ∧
    meromorphicOrderAt (delta B L J) z = (finrank ℂ (rootSpace A z) : WithTop ℤ) :=
  multiplicity p q h r (frequent_regular p q h r a)

variable {ι : Type} [Fintype ι]

/-- Chapter 19, part 1, for arbitrary meromorphic factors on a punctured
neighbourhood. Their assigned values at the centre need not multiply to d(z). -/
theorem net_count (a : ∀ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet)
    (X : ι → ℂ → ℂ) (hx : ∀ i, MeromorphicAt (X i) z)
    (fac : delta B L J =ᶠ[𝓝[≠] z] fun x => ∏ i, X i x) :
    FiniteDimensional ℂ (rootSpace A z) ∧
      (finrank ℂ (rootSpace A z) : WithTop ℤ) = ∑ i, meromorphicOrderAt (X i) z := by
  obtain ⟨f,e⟩ := multiplicity p q h r a
  refine ⟨f,?_⟩
  rw [← e,meromorphicOrderAt_congr fac,meromorphicOrderAt_fun_prod (fun i _ => hx i)]

/-- For the rational mass-level factors the isolation hypothesis follows
from factorization on the physical sheet. Roots at different levels can cancel. -/
theorem channel_count {m : ι → ℝ} (C : ι → Channels)
    (fac : Factorizes m (transmission ∘ C) (delta B L J)) (s : physical m z) :
    FiniteDimensional ℂ (rootSpace A z) ∧
      (finrank ℂ (rootSpace A z) : WithTop ℤ) =
        ∑ i, meromorphicOrderAt (transmission (C i)) (momentum (m i) z) := by
  obtain ⟨f,e⟩ := multiplicity p q h r (isolated p q h C fac s r)
  exact ⟨f,e.symm.trans (determinant_order h C fac s r)⟩

end Toda.Mult
