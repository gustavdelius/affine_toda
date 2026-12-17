import CoherentTests
open Filter Topology Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {R : Type} [Fintype R] [DecidableEq R]
  {A : ℕ → H R →L[ℂ] H R} {q : ℕ → ℕ}

def Determined (A : ℕ → H R →L[ℂ] H R) (q : ℕ → ℕ) : Prop :=
  ∀ᶠ n in atTop, ∀ W V, ∀ (u : Field (Index W R)) (v : Field (Index V R)),
    ∃ c, Tendsto (fun i => inner ℂ (test u) ((A i ^ sample q (dt n) i) (test v)))
      atTop (𝓝 c)

theorem sampled_value {f : ℕ → ℕ} {U : ℝ → H R →L[ℂ] H R}
    (hf : Tendsto f atTop atTop) (h : GridLimit (A ∘ f) (q ∘ f) U)
    (x y : H R) {n : ℕ} {c : ℂ}
    (hc : Tendsto (fun i => inner ℂ y ((A i ^ sample q (dt n) i) x)) atTop (𝓝 c)) :
    inner ℂ y (U (dt n) x) = c := by
  have ht := h.strong id (sample (q ∘ f) (dt n)) (fun _ => x) _ x tendsto_id
    (sample_time h.refine (dt_pos n)) tendsto_const_nhds
  exact tendsto_nhds_unique (tendsto_const_nhds.inner ht) (hc.comp hf)

theorem Determined.unique (hd : Determined A q) {f g : ℕ → ℕ}
    {U V : ℝ → H R →L[ℂ] H R} (hf : Tendsto f atTop atTop) (hg : Tendsto g atTop atTop)
    (hu : GridLimit (A ∘ f) (q ∘ f) U) (hv : GridLimit (A ∘ g) (q ∘ g) V)
    (t : ℝ) (ht : 0 ≤ t) : U t = V t := by
  refine reciprocal_ext hu.evolution hv.evolution ?_ t ht
  filter_upwards [hd] with n hn
  apply tests_ext
  intro W V u v
  obtain ⟨c,hc⟩ := hn W V u v
  exact (sampled_value hf hu _ _ hc).trans (sampled_value hg hv _ _ hc).symm

theorem Determined.full (hd : Determined A q) (hq : Tendsto q atTop atTop)
    (he : ∀ f : ℕ → ℕ, Tendsto f atTop atTop →
      ∃ (g : ℕ → ℕ) (V : ℝ → H R →L[ℂ] H R),
        Tendsto g atTop atTop ∧ GridLimit (A ∘ f ∘ g) (q ∘ f ∘ g) V) :
    ∃ U, GridLimit A q U := by
  obtain ⟨f,U,hf,hu⟩ := he id tendsto_id
  refine ⟨U,hq,?_⟩
  intro a k x t v ha ht hx
  have hn : 0 ≤ t := ge_of_tendsto ht (Eventually.of_forall fun j =>
    mul_nonneg (Nat.cast_nonneg _) (dt_pos _).le)
  apply tendsto_of_subseq_tendsto
  intro d hd'
  obtain ⟨g,V,hg,hv⟩ := he (a ∘ d) (ha.comp hd')
  have heq : U t = V t := hd.unique hf ((ha.comp hd').comp hg) hu hv t hn
  rw [heq]
  exact ⟨g,hv.strong id (k ∘ d ∘ g) (x ∘ d ∘ g) _ _ tendsto_id
    (ht.comp (hd'.comp hg)) (hx.comp (hd'.comp hg))⟩

end Toda.Cylinder.Sine
