module

public import TodaHeat.PhaseOrder
public import TodaHeat.PhaseCollect

/-! The positive radii are precisely the lower-half-plane zeros and
poles of the cyclic level. Discard points of net order zero. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open Toda.Cyclic (κ)
open Toda.CyclicLimit (Particle)
variable {h : ℕ} [NeZero h] {m M r : ℝ} {a : ZMod h} {z : ℂ}

def roots (m : ℝ) (a : ZMod h) (M : ℝ) : Finset ℝ :=
  (radii (channels h m M) (fun i => κ m a i.val)).filter
    (fun r => order m a M (point r) ≠ 0)

theorem mem_roots : r ∈ roots m a M ↔ 0 < r ∧ order m a M (point r) ≠ 0 := by
  rw [roots,Finset.mem_filter]
  refine ⟨fun p => ⟨(Finset.mem_filter.mp p.1).2,p.2⟩,fun p => ⟨?_,p.2⟩⟩
  obtain ⟨i,hi,e⟩ := Finset.exists_ne_zero_of_sum_ne_zero (show
      (∑ i ∈ channels h m M, jump (κ m a i.val) (point r)) ≠ 0 from p.2)
  refine Finset.mem_filter.mpr ⟨Finset.mem_image.mpr ⟨i,hi,?_⟩,p.1⟩
  by_contra n
  exact e (jump_off p.1 (Ne.symm n))

theorem lower_iff (hm : 0 < m) :
    z.im < 0 ∧ meromorphicOrderAt (levelC m a M) z ≠ 0 ↔
      ∃ r ∈ roots m a M, z = point r := by
  rw [order_eq,← WithTop.coe_zero,Ne,WithTop.coe_inj]
  constructor
  · rintro ⟨b,u⟩
    obtain ⟨r,e,_⟩ := support hm u
    subst z
    exact ⟨r,mem_roots.mpr ⟨by simpa [point] using b,u⟩,rfl⟩
  · rintro ⟨r,b,rfl⟩
    obtain ⟨p,u⟩ := mem_roots.mp b
    exact ⟨by simpa [point] using p,u⟩

theorem root_bound (hm : 0 < m) (hr : r ∈ roots m a M) : 0 < r ∧ r ≤ M := by
  obtain ⟨p,e⟩ := mem_roots.mp hr
  obtain ⟨s,u,b,_⟩ := support hm e
  rw [← point_injective u,abs_of_pos p] at b
  exact ⟨p,b⟩

theorem roots_weight (m : ℝ) (a : ZMod h) (M : ℝ) (f : ℝ → ℝ) (hf : ∀ r, f (-r) = -f r) :
    (∑ r ∈ roots m a M, (order m a M (point r) : ℝ) * f r) =
      ∑ i ∈ channels h m M, f (κ m a i.val) := by
  rw [← collect (channels h m M) (fun i => κ m a i.val) f hf]
  refine Finset.sum_subset (Finset.filter_subset _ _) ?_
  intro r hr hn
  have e : order m a M (point r) = 0 := by
    by_contra n
    exact hn (Finset.mem_filter.mpr ⟨hr,n⟩)
  rw [e,Int.cast_zero,zero_mul]

end Toda.Phase
