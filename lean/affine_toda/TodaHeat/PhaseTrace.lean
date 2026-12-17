module

public import TodaHeat.PhaseRoots

/-! Both spectral representations, with signed meromorphic orders. The
second uses the normalized coordinate w = r/M at the positive roots. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open MeasureTheory Set
open Toda.Cyclic (κ)
open Toda.CyclicLimit (Particle)
open Toda.Classical (particleMass)
variable {h : ℕ} [NeZero h] {m M t w : ℝ} {a : ZMod h}

def discrete (m : ℝ) (a : ZMod h) (M t : ℝ) : ℝ :=
  ∑ r ∈ roots m a M, (order m a M (point r) : ℝ) * Real.exp (-t*(M^2-r^2))

def spectral (m : ℝ) (a : ZMod h) (t : ℝ) : ℂ :=
  ∑ M ∈ masses h m, ((discrete m a M t : ℂ) +
    (∫ k in Ioi (0:ℝ), continuum M t (level m a M) k))

theorem discrete_eq (m : ℝ) (a : ZMod h) (M t : ℝ) :
    discrete m a M t = ∑ i ∈ channels h m M, atom M (κ m a i.val) t := by
  rw [← roots_weight m a M (fun r => atom M r t) (fun r => atom_neg M r t)]
  refine Finset.sum_congr rfl fun r hr => ?_
  rw [atom,Real.sign_of_pos (mem_roots.mp hr).1,one_mul]

theorem spectral_eq (m : ℝ) (a : ZMod h) (ht : 0 < t) :
    spectral m a t = (↑(∑ i : Particle h, Gauss.term
      (particleMass m i.val) (κ m a i.val) t) : ℂ) := by
  unfold spectral
  simp_rw [discrete_eq]
  exact levels_formula m a ht

def widths (m : ℝ) (a : ZMod h) (M : ℝ) : Finset ℝ :=
  (roots m a M).image (fun r => r/M)

theorem mem_widths (hm : 0 < m) :
    w ∈ widths m a M ↔ 0 < w ∧ w ≤ 1 ∧ order m a M (point (M*w)) ≠ 0 := by
  rw [widths,Finset.mem_image]
  constructor
  · rintro ⟨r,hr,rfl⟩
    obtain ⟨p,b⟩ := root_bound hm hr
    have q := p.trans_le b
    rw [mul_div_cancel₀ _ q.ne']
    exact ⟨div_pos p q,(div_le_one q).mpr b,(mem_roots.mp hr).2⟩
  · rintro ⟨p,_,e⟩
    obtain ⟨_,_,_,q⟩ := support hm e
    exact ⟨M*w,mem_roots.mpr ⟨mul_pos q p,e⟩,mul_div_cancel_left₀ _ q.ne'⟩

theorem widths_eq (a : ZMod h) (M t : ℝ) (hm : 0 < m) :
    (∑ w ∈ widths m a M, (order m a M (point (M*w)) : ℝ) *
      Real.exp (-t*M^2*(1-w^2)) * Gauss.erf (M*w*Real.sqrt t)) =
      ∑ i ∈ channels h m M, Gauss.term M (κ m a i.val) t := by
  rw [← roots_weight m a M (fun r => Gauss.term M r t) (fun r => Gauss.term_neg M r t)]
  have inj : InjOn (fun r => r/M) (roots m a M) := by
    intro r hr s _ e
    have b := root_bound hm hr
    exact (div_left_inj₀ (b.1.trans_le b.2).ne').mp e
  rw [widths,Finset.sum_image inj]
  refine Finset.sum_congr rfl fun r hr => ?_
  have b := root_bound hm hr
  have q := (b.1.trans_le b.2).ne'
  have e : -t*M^2*(1-(r/M)^2) = -t*(M^2-r^2) := by field_simp
  rw [mul_div_cancel₀ _ q,e,Gauss.term,mul_assoc]

theorem spectral_erf (a : ZMod h) (hm : 0 < m) (ht : 0 < t) :
    spectral m a t = (↑(∑ M ∈ masses h m, ∑ w ∈ widths m a M,
      (order m a M (point (M*w)) : ℝ) * Real.exp (-t*M^2*(1-w^2)) *
        Gauss.erf (M*w*Real.sqrt t)) : ℂ) := by
  rw [spectral,Complex.ofReal_sum]
  refine Finset.sum_congr rfl fun M _ => ?_
  rw [widths_eq a M t hm,discrete_eq]
  exact (level_formula m a M ht).2

end Toda.Phase
