module

public import TodaMultiplicity.Multiplicity
public import TodaMultiplicity.MeroPole
public import TodaMultiplicity.RankStable
public import TodaMultiplicity.RankChain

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
  (n : delta B L J z = 0)
include p q h r a n

/-- At an eigenvalue the pole order measures the longest chain. The
determinant order counts the entire root space, which can be larger. -/
theorem longest_chain :
    ∃ k : ℕ, meromorphicOrderAt (R A) z = ((-(k:ℤ)-1 : ℤ) : WithTop ℤ) ∧
      JordanChain A z k ∧ (∀ j, JordanChain A z j → j ≤ k) ∧
      kerPower (shift A z) k ≠ rootSpace A z ∧
      kerPower (shift A z) (k+1) = rootSpace A z ∧
      k+1 ≤ finrank ℂ (rootSpace A z) := by
  obtain ⟨k,e,t⟩ := pole_order p q h r a n
    ((small_circles p q h r a).mono fun _ c => c.finite)
  have u := stabilization q (resolves q a) (meromorphic p q h r a)
  obtain ⟨ρ,⟨zero,ne,b⟩,st,eq⟩ := (t.and (u.and (range_root p q h r a))).exists
  have f := (st (k+1)).mpr zero
  have j := mt (st k).mp ne
  obtain ⟨c,m⟩ := sharp_chain j f
  rw [eq] at b
  exact ⟨k,e,c,m,j,f,b⟩

theorem simple_zero (o : meromorphicOrderAt (delta B L J) z = 1) :
    finrank ℂ (rootSpace A z) = 1 ∧ kerPower (shift A z) 1 = rootSpace A z ∧
      meromorphicOrderAt (R A) z = -1 := by
  have d : finrank ℂ (rootSpace A z) = 1 := by
    exact_mod_cast (multiplicity p q h r a).2.symm.trans o
  obtain ⟨k,e,_,_,_,f,b⟩ := longest_chain p q h r a n
  have t : k = 0 := by omega
  subst k
  exact ⟨d,f,by simpa using e⟩

end Toda.Mult
