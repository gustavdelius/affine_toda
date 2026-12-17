module

public import Mathlib.Analysis.Meromorphic.Order
public import Mathlib.Analysis.Complex.Basic

/-! Continue a non-real identity to punctured complex neighborhoods,
including the real axis. Values assigned at poles play no role. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Filter Topology Complex

variable {z : ℂ}

theorem extend {f g : ℂ → ℂ} (hf : MeromorphicAt f z) (hg : MeromorphicAt g z)
    (h : ∀ᶠ w in 𝓝[≠] z, w.im ≠ 0 → f w = g w) : f =ᶠ[𝓝[≠] z] g := by
  by_cases hz : z.im = 0
  · rcases (hf.sub hg).eventually_eq_zero_or_eventually_ne_zero with t|t
    · exact t.mono (fun _ hw => sub_eq_zero.mp hw)
    obtain ⟨r,hr,H⟩ := Metric.mem_nhdsWithin_iff.mp (h.and t)
    let w := z + ((r/2 : ℝ):ℂ) * I
    have im : w.im ≠ 0 := by simpa [w,hz] using (half_pos hr).ne'
    have ne : w ≠ z := fun eq => im ((congrArg Complex.im eq).trans hz)
    have b : w ∈ Metric.ball z r := by
      rw [Metric.mem_ball, dist_eq_norm]
      simpa [w,norm_mul,abs_of_pos hr] using half_lt_self hr
    obtain ⟨e,n⟩ := H (show w ∈ Metric.ball z r ∩ {z}ᶜ from ⟨b,ne⟩)
    exact False.elim (n (sub_eq_zero.mpr (e im)))
  · have t : ∀ᶠ w in 𝓝 z, w.im ≠ 0 := (continuous_im.tendsto z).eventually_ne hz
    exact (h.and (t.filter_mono nhdsWithin_le_nhds)).mono (fun _ he => he.1 he.2)

variable {C : Type*} [Fintype C] {D : ℂ → ℂ} {X : C → ℂ → ℂ}

theorem product_germ (hd : MeromorphicAt D z) (hx : ∀ b, MeromorphicAt (X b) z)
    (h : ∀ᶠ w in 𝓝[≠] z, w.im ≠ 0 → D w = ∏ b, X b w) :
    D =ᶠ[𝓝[≠] z] (fun w => ∏ b, X b w) :=
  extend hd (MeromorphicAt.fun_prod (F := X) (fun b _ => hx b)) h

theorem product_order (hd : MeromorphicAt D z) (hx : ∀ b, MeromorphicAt (X b) z)
    (h : ∀ᶠ w in 𝓝[≠] z, w.im ≠ 0 → D w = ∏ b, X b w) :
    meromorphicOrderAt D z = ∑ b, meromorphicOrderAt (X b) z :=
  (meromorphicOrderAt_congr (product_germ hd hx h)).trans
    (meromorphicOrderAt_fun_prod (f := X) (fun b _ => hx b))

end Toda.Jost
