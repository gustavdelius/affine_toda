module

public import TodaWell.Roots

@[expose] public section
noncomputable section
namespace Toda.Well
open Filter Topology Complex MeasureTheory Set Toda.Channel

variable {a c t M : ℝ} {z b : ℂ}

variable {X : ℂ → ℂ} (D : Divisor X)

def widths (M : ℝ) (D : Divisor X) : Finset ℝ := D.roots.image fun b => b.re / M
def order (M : ℝ) (D : Divisor X) (w : ℝ) := D.ord ↑(M*w)

theorem width_root (h : BoundedRoots M X) (hb : b ∈ D.roots) :
    ∃ w : ℝ, |w| ≤ 1 ∧ b = ↑(M*w) := by
  obtain ⟨w,q,e⟩ := h _ ((D.support b).mp hb).2
  exact ⟨w,q,mul_left_cancel₀ (neg_ne_zero.mpr I_ne_zero) e⟩

variable (hm : 0 < M) (h : BoundedRoots M X)
include hm h

theorem recover (hb : b ∈ D.roots) : ↑(M*(b.re/M)) = b := by
  obtain ⟨w,_,rfl⟩ := width_root D h hb
  rw [ofReal_re,mul_div_cancel₀ _ hm.ne']

theorem width_mem {w : ℝ} :
    w ∈ widths M D ↔ 0 < w ∧ w ≤ 1 ∧ meromorphicOrderAt X (-I * ↑(M*w)) ≠ 0 := by
  rw [widths,Finset.mem_image]
  constructor
  · rintro ⟨b,hb,rfl⟩
    obtain ⟨u,q,e⟩ := width_root D h hb
    refine ⟨div_pos (D.pos b hb) hm,?_,?_⟩
    · rw [e,ofReal_re,mul_div_cancel_left₀ _ hm.ne']
      exact (abs_le.mp q).2
    · rw [recover D hm h hb]
      exact ((D.support b).mp hb).2
  · rintro ⟨p,_,r⟩
    exact ⟨↑(M*w),(D.support _).mpr ⟨by rw [ofReal_re]; exact mul_pos hm p,r⟩,
      by rw [ofReal_re,mul_div_cancel_left₀ _ hm.ne']⟩

theorem width_injective : InjOn (fun b : ℂ => b.re/M) (D.roots : Set ℂ) := by
  intro x hx y hy e
  rw [← recover D hm h hx,← recover D hm h hy]
  exact congrArg (fun u : ℝ => (↑(M*u):ℂ)) e

omit hm h in
theorem signed_order (M w : ℝ) : meromorphicOrderAt X (-I * ↑(M*w)) = ↑(order M D w) :=
  D.order _

omit hm h in
theorem opposite (r : RationalLevel X) (M w : ℝ) : order M D (-w) = -order M D w := by
  obtain ⟨S,n,f⟩ := r.factors
  have e (u : ℝ) : order M D u = n (-I * ↑(M*u)) :=
    WithTop.coe_inj.mp ((signed_order D M u).symm.trans (factor_order f _))
  rw [e,e,mul_neg,ofReal_neg,mul_neg,order_reflect f r.reciprocal]

end Toda.Well
