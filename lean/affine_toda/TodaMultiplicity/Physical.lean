module

public import TodaMultiplicity.Net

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

open Toda.Sector (graph)
open Module

/-- The physical operator P + JL, on the original domain of P. -/
def perturbed (P : E →ₗ.[ℂ] E) (L : E →L[ℂ] F) (J : F →L[ℂ] E) : E →ₗ.[ℂ] E :=
  (J.comp L).toLinearMap +ᵥ P

variable {P : E →ₗ.[ℂ] E}

omit [CompleteSpace E] in
theorem free_graph (P : E →ₗ.[ℂ] E) : Realizes (graph P) (-P) := by
  intro x y
  change (∃ t : x ∈ P.domain, P ⟨x,t⟩ = y) ↔
    ∃ t : x ∈ P.domain, -P ⟨x,t⟩ = -y
  simp

omit [CompleteSpace E] [CompleteSpace F] in
theorem perturbed_graph (P : E →ₗ.[ℂ] E) (L : E →L[ℂ] F) (J : F →L[ℂ] E) :
    Realizes (Riesz.shifted (graph P) L J) (-(perturbed P L J)) := by
  intro x y
  change (∃ t : x ∈ P.domain, P ⟨x,t⟩ = y - J (L x)) ↔
    ∃ t : x ∈ P.domain, -(J (L x) + P ⟨x,t⟩) = -y
  simp only [neg_inj,eq_sub_iff_add_eq']

/-- Root subspace of the physical operator T, formed before taking a dimension. -/
def roots (T : E →ₗ.[ℂ] E) (z : ℂ) := rootSpace (-T) z

def algebraic (T : E →ₗ.[ℂ] E) (z : ℂ) := finrank ℂ (roots T z)

variable [SecondCountableTopology E] [SecondCountableTopology F]
  (h : Ideals (-P) L J w) (r : z ∈ P.resolventSet)
include h r

/-- A punctured neighbourhood in the free resolvent domain and local
meromorphic factors suffice. No global branch of the logarithm is needed. -/
theorem factor_count {ι : Type} [Fintype ι] (X : ι → ℂ → ℂ)
    (hx : ∀ i, MeromorphicAt (X i) z) (nx : ∀ i, meromorphicOrderAt (X i) z ≠ ⊤)
    (fac : delta (-P) L J =ᶠ[𝓝[≠] z] fun x => ∏ i, X i x) :
    (∀ᶠ x in 𝓝[≠] z, x ∈ (perturbed P L J).resolventSet) ∧
    FiniteDimensional ℂ (roots (perturbed P L J) z) ∧
    (algebraic (perturbed P L J) z : WithTop ℤ) = ∑ i, meromorphicOrderAt (X i) z := by
  have b := LinearPMap.mem_resolventSet_neg_iff.mpr r
  have a : ∀ᶠ x in 𝓝[≠] z, -x ∈ (-(perturbed P L J)).resolventSet := by
    have u := eventually_all.mpr fun i =>
      (meromorphicOrderAt_ne_top_iff_eventually_ne_zero (hx i)).mp (nx i)
    filter_upwards [u,fac,(free_near b).filter_mono nhdsWithin_le_nhds] with x ux fx bx
    apply (regular (free_graph P) (perturbed_graph P L J) h bx).mp
    rw [fx]
    exact Finset.prod_ne_zero_iff.mpr fun i _ => ux i
  exact ⟨a.mono fun _ v => LinearPMap.mem_resolventSet_neg_iff.mp v,
    net_count (free_graph P) (perturbed_graph P L J) h b a X hx fac⟩

end Toda.Mult
