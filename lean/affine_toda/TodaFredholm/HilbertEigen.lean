module

public import TodaFredholm.AtomUnit
public import TodaFredholm.HilbertKonno

/-! A determinant zero detects an actual eigenvector of the perturbed
generator at a free resolvent point. No eigenvalue product is assumed. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Toda.Generation (Realizes)
open Toda.Sector (R)

variable {F : Type} [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
    [SecondCountableTopology F]

theorem det_kernel {K : F →L[ℂ] F} (s : Summable K.singularValue) :
    Det.detOneAdd K = 0 ↔ ∃ x : F, x ≠ 0 ∧ (1 + K) x = 0 := by
  constructor
  · intro h
    have k := ContinuousLinearMap.isCompactOperator_of_nuclearENorm_ne_top
      (K.nuclearENorm_ne_top_iff_summable.mpr s)
    rcases k.hasEigenvalue_or_mem_resolventSet (show (-1 : ℂ) ≠ 0 by simp) with e | e
    · obtain ⟨x, hx⟩ := e.exists_hasEigenvector
      have a : K x = (-1 : ℂ) • x := hx.apply_eq_smul
      refine ⟨x, hx.2, ?_⟩
      change x + K x = 0
      simp [a]
    · rw [spectrum.mem_resolventSet_iff, ← IsUnit.neg_iff] at e
      have t : IsUnit (1 + K) := by
        simpa only [map_neg, map_one, neg_sub, sub_neg_eq_add, add_comm] using e
      exact ((det_unit s).mpr t h).elim
  · rintro ⟨x, hx, h⟩
    by_contra n
    obtain ⟨T, _, u⟩ := isUnit_iff_exists.mp ((det_unit s).mp n)
    have t : T ((1 + K) x) = x := DFunLike.congr_fun u x
    rw [h, map_zero] at t
    exact hx t.symm

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {A B : E →ₗ.[ℂ] E} {G : E → E → Prop} {z : ℂ} {L : E →L[ℂ] F} {J : F →L[ℂ] E}

theorem det_eigen (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
    (r : -z ∈ B.resolventSet) (s : Summable (L.comp ((R B z).comp J)).singularValue) :
    Det.detOneAdd (L.comp ((R B z).comp J)) = 0 ↔
      ∃ x : A.domain, (x : E) ≠ 0 ∧ A x = (-z) • (x : E) := by
  let H := fun x y : E => G x (y - (-z) • x)
  have g : ∀ x y, H x y ↔ R B z y = x :=
    (Well.graph_criterion (S := R B z) p).mp (LinearPMap.isResolventAt_resolvent r)
  have a (x : E) : Riesz.shifted H L J x 0 ↔
      ∃ h : x ∈ A.domain, A ⟨x, h⟩ = (-z) • x := by
    change G x (0 - J (L x) - (-z) • x) ↔ _
    rw [sub_right_comm]
    change Riesz.shifted G L J x (0 - (-z) • x) ↔ _
    rw [q, zero_sub, neg_neg]
  rw [det_kernel s]
  change (∃ t, t ≠ 0 ∧ Riesz.birman L J (R B z) t = 0) ↔ _
  rw [← Riesz.eigen H L J (R B z) g]
  constructor
  · rintro ⟨x, hx, h⟩
    obtain ⟨d, e⟩ := (a x).mp h
    exact ⟨⟨x, d⟩, hx, e⟩
  · rintro ⟨x, hx, e⟩
    exact ⟨x, hx, (a x).mpr ⟨x.property, e⟩⟩

end Toda.Fred
