module

public import LeeYang.Boundary
public import LeeYang.Transmission

@[expose] public section

/-! Pointwise versions. Continuity is required only at the arguments in
the final formulas, never at auxiliary factors used to prove them. -/
open Complex Filter Topology
open scoped Real
noncomputable section
namespace Toda.LeeYang

private theorem unit_at {F G : ℂ → ℂ} {p : ℂ}
    (e : ∀ᶠ z in 𝓝[≠] p, F z * G (-z) = 1)
    (hf : ContinuousAt F p) (hg : ContinuousAt G (-p)) : F p * G (-p) = 1 :=
  at_regular (f := fun z => F z * G (-z)) (g := fun _ => 1) e
    (hf.mul (hg.comp (f := fun z => -z) continuousAt_id.neg)) continuousAt_const

private theorem boot_at {F : ℂ → ℂ} {p : ℂ}
    (e : ∀ᶠ z in 𝓝[≠] p, F (z+2*d) * F (z-2*d) = F z)
    (h : ContinuousAt F p) (hp : ContinuousAt F (p+2*d)) (hm : ContinuousAt F (p-2*d)) :
    F (p+2*d) * F (p-2*d) = F p :=
  at_regular (f := fun z => F (z+2*d) * F (z-2*d)) (g := F) e
    ((hp.comp (f := fun z => z+2*d) (continuousAt_id.add continuousAt_const)).mul
      (hm.comp (f := fun z => z-2*d) (continuousAt_id.sub continuousAt_const))) h

theorem bulk_unitarity_at {p : ℂ} (h : ContinuousAt S p) (k : ContinuousAt S (-p)) :
    S p * S (-p) = 1 := unit_at (S_unitarity p) h k

theorem bulk_bootstrap_at {p : ℂ} (h : ContinuousAt S p)
    (hp : ContinuousAt S (p+2*d)) (hm : ContinuousAt S (p-2*d)) :
    S (p+2*d) * S (p-2*d) = S p := boot_at (S_bootstrap p) h hp hm

theorem transmission_unitarity_at {b p : ℂ}
    (h : ContinuousAt (T b) p) (k : ContinuousAt (Tbar b) (-p)) :
    T b p * Tbar b (-p) = 1 := unit_at (T_unitarity b p) h k

theorem transmission_reverse_at {b p : ℂ}
    (h : ContinuousAt (Tbar b) p) (k : ContinuousAt (T b) (-p)) :
    Tbar b p * T b (-p) = 1 := unit_at (Tbar_unitarity b p) h k

theorem transmission_bootstrap_at {b p : ℂ} (h : ContinuousAt (T b) p)
    (hp : ContinuousAt (T b) (p+2*d)) (hm : ContinuousAt (T b) (p-2*d)) :
    T b (p+2*d) * T b (p-2*d) = T b p := boot_at (T_bootstrap b p) h hp hm

theorem reverse_bootstrap_at {b p : ℂ} (h : ContinuousAt (Tbar b) p)
    (hp : ContinuousAt (Tbar b) (p+2*d)) (hm : ContinuousAt (Tbar b) (p-2*d)) :
    Tbar b (p+2*d) * Tbar b (p-2*d) = Tbar b p := boot_at (Tbar_bootstrap b p) h hp hm

/-- Three equations, each on its own regular domain. -/
structure Reflection (F : ℂ → ℂ) : Prop where
  unitary (p : ℂ) : ContinuousAt F p → ContinuousAt F (-p) → F p * F (-p) = 1
  crossing (p : ℂ) : ContinuousAt F (π*I/2-p) → ContinuousAt S (2*p) →
    ContinuousAt F (π*I/2+p) → F (π*I/2-p) = S (2*p) * F (π*I/2+p)
  bootstrap (p : ℂ) : ContinuousAt F p → ContinuousAt F (p+2*d) → ContinuousAt S (2*p) →
    ContinuousAt F (p-2*d) → F p = F (p+2*d) * S (2*p) * F (p-2*d)

private theorem regular_reflection (F : ℂ → ℂ)
    (hu : ∀ p : ℂ, ∀ᶠ z in 𝓝[≠] p, F z * F (-z) = 1)
    (hc : ∀ p : ℂ, ∀ᶠ z in 𝓝[≠] p, F (π*I/2-z) = S (2*z) * F (π*I/2+z))
    (hb : ∀ p : ℂ, ∀ᶠ z in 𝓝[≠] p, F z = F (z+2*d) * S (2*z) * F (z-2*d)) :
    Reflection F where
  unitary p := unit_at (hu p)
  crossing p hm hs hp := at_regular (f := fun z => F (π*I/2-z))
    (g := fun z => S (2*z) * F (π*I/2+z)) (hc p)
    (hm.comp (f := fun z => π*I/2-z) (continuousAt_const.sub continuousAt_id))
    ((hs.comp (f := fun z => 2*z) (continuousAt_const.mul continuousAt_id)).mul
      (hp.comp (f := fun z => π*I/2+z) (continuousAt_const.add continuousAt_id)))
  bootstrap p h hp hs hm := at_regular (f := F)
    (g := fun z => F (z+2*d) * S (2*z) * F (z-2*d)) (hb p) h
    (((hp.comp (f := fun z => z+2*d) (continuousAt_id.add continuousAt_const)).mul
      (hs.comp (f := fun z => 2*z) (continuousAt_const.mul continuousAt_id))).mul
      (hm.comp (f := fun z => z-2*d) (continuousAt_id.sub continuousAt_const)))

theorem identity_reflection : Reflection KId :=
  regular_reflection KId KId_unitarity KId_crossing KId_bootstrap

theorem reflection (b : ℂ) : Reflection (K b) :=
  regular_reflection (K b) (K_unitarity b) (K_crossing b) (K_bootstrap b)

theorem sign_preserves_first_two (p : ℂ) :
    ∀ᶠ z in 𝓝[≠] p, (-KId z) * (-KId (-z)) = 1 ∧
      -KId (π*I/2-z) = S (2*z) * (-KId (π*I/2+z)) := by
  filter_upwards [KId_unitarity p, KId_crossing p] with z hu hc
  rw [neg_mul_neg, hu, hc, mul_neg]
  exact ⟨rfl, rfl⟩

/-- The negative sign fails even after restricting all factors to regular points. -/
theorem negative_not_reflection : ¬ Reflection (fun z => -KId z) := by
  intro h
  have ex : ∀ᶠ z in 𝓝[≠] (0:ℂ), ContinuousAt KId z ∧ ContinuousAt KId (z+2*d) ∧
      ContinuousAt S (2*z) ∧ ContinuousAt KId (z-2*d) ∧
      -KId z ≠ (-KId (z+2*d)) * S (2*z) * (-KId (z-2*d)) := by
    have h₂ := ((hasDerivAt_id' (0:ℂ)).const_mul 2).tendsto_nhdsNE (by norm_num)
    filter_upwards [(KId_meromorphic 0).eventually_continuousAt,
      (translate 0 (2*d)).eventually (KId_meromorphic _).eventually_continuousAt,
      h₂.eventually (S_meromorphic _).eventually_continuousAt,
      (translate 0 (-(2*d))).eventually (KId_meromorphic _).eventually_continuousAt,
      wrong_sign 0] with z a b c e f
    exact ⟨a, b, c, by simpa only [sub_eq_add_neg] using e, f⟩
  obtain ⟨z, a, b, c, e, f⟩ := ex.exists
  exact f (h.bootstrap z a.neg b.neg c e.neg)

end Toda.LeeYang
