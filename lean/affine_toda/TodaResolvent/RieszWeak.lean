module

public import TodaResolvent.RieszBlock
public import TodaProof.WeakRoots

/-! Riesz rank and multiplicity in the H² graph of the shifted matrix Schrödinger operator. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]

open Toda.WeakDomain Toda.Spectrum Toda.Control Toda.Domain

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ}
  {R : ℂ → State ι →L[ℂ] State ι}

theorem tower_graph (V : ℝ → ι → ι → ℂ) (z : ℂ) (n : ℕ) (x : State ι) :
    tower (Graph V z) n x ↔ WeakDomain.tower V z n x := by
  induction n generalizing x with
  | zero => rfl
  | succ n ih => simp only [tower,WeakDomain.tower,ih]

theorem weak_spectral (h : Resolves (Graph V z) R z) (m : MeromorphicAt R z) :
    ∀ᶠ r in 𝓝[>] (0:ℝ),
      (∀ x, projection R z r (projection R z r x) = projection R z r x) ∧
      Set.range (projection R z r) = rootSpace V z ∧
      ∃ n, ∀ x, WeakDomain.tower V z n (projection R z r x) := by
  simpa only [rootSpace, tower_graph] using spectral h m

theorem weak_block (h : Resolves (Graph V z) R z) (m : MeromorphicAt R z) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), IsNilpotent (part R z r) ∧
      ∀ x : space R z r, Graph V z x.val (part R z r x).val :=
  restricted h m

theorem jordan_rank {k : ι → ℂ} {p : Closed k → ℕ} {q : Closed k → ι → ℝ → Taylor}
    (pot : Potential V) (a : Exponential V z k) (hk : ∀ i, 0 ≤ (k i).re)
    (d : Channels V z p q) (h : Resolves (Graph V z) R z) (m : MeromorphicAt R z) :
    ∀ᶠ r in 𝓝[>] (0:ℝ),
      FiniteDimensional ℂ (space R z r) ∧ Module.finrank ℂ (space R z r) = ∑ c, p c := by
  obtain ⟨e,_,dim⟩ := jordan_chains pot a hk d
  filter_upwards [weak_spectral h m] with r hr
  have eq : space R z r = Submodule.span ℂ (Set.range (classVector d)) :=
    SetLike.coe_injective (hr.2.1.trans e)
  rw [eq]
  exact ⟨FiniteDimensional.span_of_finite ℂ (Set.finite_range _),dim⟩

end Toda.Riesz
