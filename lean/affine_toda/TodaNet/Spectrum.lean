module

public import TodaContinuum.Jordan
public import TodaNet.EdgeSheet

/-! Resolvent set of the weak operator on the physical Hilbert subspace.
The bounded inverse acts on the sum-zero plane itself. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

open Toda.WeakDomain
open Toda.Modal (plane restricted)

def resolventSet (m : ℝ) (a : ZMod h) (ξ : ℂ) : Set ℂ :=
  {w | ∃ R : plane h →L[ℂ] plane h, ∀ u r : plane h, Graph (matrix m a ξ) w u.val r.val ↔ R r = u}

def spectrum (m : ℝ) (a : ZMod h) (ξ : ℂ) : Set ℂ := (resolventSet m a ξ)ᶜ

def isolated (m : ℝ) (a : ZMod h) (ξ z : ℂ) : Prop :=
  z ∈ spectrum m a ξ ∧ ∀ᶠ w in 𝓝[≠] z, w ∈ resolventSet m a ξ

theorem resolvent_bound (hz : z ∈ resolventSet m a ξ) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ u r, restricted (matrix m a ξ) z u r → ‖u‖ ≤ C * ‖r‖ := by
  obtain ⟨R,e⟩ := hz
  refine ⟨‖R‖,R.opNorm_nonneg,?_⟩
  rintro u r ⟨hu,hr,g⟩
  let U : plane h := ⟨u,hu⟩
  let F : plane h := ⟨r,hr⟩
  have t : R F = U := (e U F).mp g
  change ‖U‖ ≤ ‖R‖ * ‖F‖
  rw [← t]
  exact R.le_opNorm _

theorem cut_limit {r : ℝ} (p : ∀ E : ℝ, r ≤ E → ↑E ∈ spectrum m a ξ)
    (q : r ≤ z.re) (hz : z.im = 0) : ¬ isolated m a ξ z := by
  rintro ⟨_,e⟩
  have eq : (z.re:ℂ) = z := Complex.ext rfl (by simpa using hz.symm)
  have u : Tendsto (fun t : ℝ => (↑(z.re + t) : ℂ)) (𝓝[>] 0) (𝓝[≠] z) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_,?_⟩
    · have f : Continuous (fun t : ℝ => (↑(z.re + t) : ℂ)) := by fun_prop
      have v : Tendsto (fun t : ℝ => (↑(z.re + t) : ℂ)) (𝓝[>] 0) (𝓝 (↑(z.re + (0:ℝ)) : ℂ)) :=
        f.continuousWithinAt
      rwa [add_zero,eq] at v
    · filter_upwards [self_mem_nhdsWithin] with t ht
      change (↑(z.re + t) : ℂ) ≠ z
      exact fun h => (ne_of_gt (lt_add_of_pos_right z.re (show 0 < t from ht)))
        (ofReal_injective (h.trans eq.symm))
  have ht₀ : ∀ᶠ t : ℝ in 𝓝[>] 0, 0 < t := self_mem_nhdsWithin
  obtain ⟨t,ht,rt⟩ := (ht₀.and (u.eventually e)).exists
  exact p _ (q.trans (le_add_of_nonneg_right (le_of_lt (show 0 < t from ht)))) rt

end Toda.Net
