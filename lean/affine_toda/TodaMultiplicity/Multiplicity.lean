module

public import TodaMultiplicity.Projection
public import TodaMultiplicity.Mero
public import TodaMultiplicity.Bound
public import TodaMultiplicity.RankPower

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

open Module
variable [SecondCountableTopology E] [SecondCountableTopology F]
  (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A) (h : Ideals B L J w)
  (r : -z ∈ B.resolventSet) (a : ∀ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet)
include p q h r a

/-- A regular point is allowed. In that case both the order and rank vanish. -/
theorem small_circles :
    ∀ᶠ ρ in 𝓝[>] (0:ℝ),
      Count (fun x y => Riesz.shifted G L J x (y + z • x)) (R A) (delta B L J) z ρ := by
  have near := (free_near r).filter_mono (nhdsWithin_le_nhds (s := {z}ᶜ))
  have tr := (near.and a).mono fun _ u => resolvent_trace p q h u.1 u.2
  refine projection_count (resolves q a) (free_analytic r) (meromorphic p q h r a) tr ?_
    (h.analytic r).meromorphicAt ?_
  · filter_upwards [near,a,tr] with x b e t
    exact local_bound e b t.singular
  · exact (near.and a).mono fun _ u => (regular p q h u.1).mpr u.2

theorem range_root :
    ∀ᶠ ρ in 𝓝[>] (0:ℝ), Riesz.space (R A) z ρ = rootSpace A z :=
  (small_circles p q h r a).mono fun _ c => c.range_eq (fun _ => mem_rootSpace q)

/-- Algebraic multiplicity of z for the physical operator -A, computed on
the actual iterated domains. No transmission factorization is used. -/
theorem multiplicity :
    FiniteDimensional ℂ (rootSpace A z) ∧
    meromorphicOrderAt (delta B L J) z = (finrank ℂ (rootSpace A z) : WithTop ℤ) := by
  obtain ⟨ρ,c,e⟩ := ((small_circles p q h r a).and (range_root p q h r a)).exists
  rw [← e]
  exact ⟨c.finite,c.order⟩

theorem projection_trace :
    ∀ᶠ ρ in 𝓝[>] (0:ℝ), Schatten.HasTrace (Riesz.projection (R A) z ρ)
      (finrank ℂ (rootSpace A z) : ℂ) := by
  filter_upwards [small_circles p q h r a,range_root p q h r a] with ρ c e
  rw [← e]
  exact c.trace

end Toda.Mult
