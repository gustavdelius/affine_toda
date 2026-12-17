module

public import TodaMultiplicity.Mero
public import TodaFredholm.Perturbation
public import TodaResolvent.RieszOrder
public import Mathlib.LinearAlgebra.Eigenspace.Zero

/-! A zero of the perturbation determinant at an isolated spectral point
forces a pole of the actual resolvent. Its order is the nilpotency index
on the Riesz space, bounded by the dimension of that space. -/
@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Toda.Fred
open Toda.Sector (R)
open Toda.Generation (Realizes)

variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F] [SecondCountableTopology F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop} {w z : ℂ}

omit [CompleteSpace E] in
theorem eigen_pole (a : ∀ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet) (m : MeromorphicAt (R A) z)
    (e : ∃ x : A.domain, (x : E) ≠ 0 ∧ A x = (-z) • (x : E)) :
    meromorphicOrderAt (R A) z < 0 := by
  obtain ⟨x,nx,hx⟩ := e
  by_contra! hn
  obtain ⟨c,t⟩ := tendsto_nhds_of_meromorphicOrderAt_nonneg m hn
  have b : Tendsto (fun u => R A u x) (𝓝[≠] z) (𝓝 (c x)) :=
    ((ContinuousLinearMap.apply ℂ E (x : E)).continuous.tendsto c).comp t
  have v : Tendsto (fun u => z-u) (𝓝[≠] z) (𝓝 0) := by
    simpa using (tendsto_const_nhds (x := z)).sub
      ((tendsto_id : Tendsto id (𝓝 z) (𝓝 z)).mono_left (nhdsWithin_le_nhds (s := {z}ᶜ)))
  have u : Tendsto (fun _ : ℂ => (x : E)) (𝓝[≠] z) (𝓝 ((0:ℂ) • c x)) := by
    apply (v.smul b).congr'
    filter_upwards [a] with y hy
    have d := (LinearPMap.isResolventAt_resolvent hy).apply_smul_sub x
    rw [hx,← sub_smul,neg_sub_neg,map_smul] at d
    exact d
  exact nx ((tendsto_nhds_unique tendsto_const_nhds u).trans (zero_smul _ _))

theorem nilpotence_bound {V : Type} [AddCommGroup V] [Module ℂ V] [FiniteDimensional ℂ V]
    {N : Module.End ℂ V} {k : ℕ} (p : N ^ (k+1) = 0) (q : N ^ k ≠ 0) :
    k+1 ≤ Module.finrank ℂ V := by
  have h : IsNilpotent N := ⟨k+1,p⟩
  have a : N ^ Module.finrank ℂ V = 0 := by
    simpa only [h.charpoly_eq_X_pow_finrank,map_pow,Polynomial.aeval_X] using N.aeval_self_charpoly
  exact Nat.succ_le_of_lt (lt_of_not_ge fun le => q (pow_eq_zero_of_le le a))

variable (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
  (h : Ideals B L J w) (r : -z ∈ B.resolventSet)
  (a : ∀ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet) (n : delta B L J z = 0)
include p q h r a n

theorem pole : meromorphicOrderAt (R A) z < 0 :=
  eigen_pole a (meromorphic p q h r a) ((zero_iff p q h r).mp n)

theorem pole_order (fd : ∀ᶠ x in 𝓝[>] (0:ℝ), FiniteDimensional ℂ (Riesz.space (R A) z x)) :
    ∃ k : ℕ, meromorphicOrderAt (R A) z = ((-(k:ℤ)-1 : ℤ) : WithTop ℤ) ∧
      ∀ᶠ x in 𝓝[>] (0:ℝ), Riesz.part (R A) z x ^ (k+1) = 0 ∧
        Riesz.part (R A) z x ^ k ≠ 0 ∧ k+1 ≤ Module.finrank ℂ (Riesz.space (R A) z x) := by
  have g := pole p q h r a n
  have o : ∃ k : ℕ, meromorphicOrderAt (R A) z = ((-(k:ℤ)-1 : ℤ) : WithTop ℤ) := by
    lift meromorphicOrderAt (R A) z to ℤ using (ne_top_of_lt g) with t ht
    have tneg : t < 0 := by
      have q : (t : WithTop ℤ) < 0 := ht.symm ▸ g
      exact_mod_cast q
    exact ⟨(-t-1).toNat,congrArg (fun v : ℤ => (v : WithTop ℤ)) (by omega)⟩
  obtain ⟨k,b⟩ := o
  refine ⟨k,b,?_⟩
  filter_upwards [fd,Riesz.nilpotence_order (resolves q a) (meromorphic p q h r a) b] with x _ y
  exact ⟨y.1,y.2,nilpotence_bound y.1 y.2⟩

end Toda.Mult
