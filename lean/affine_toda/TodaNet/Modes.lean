module

public import TodaContinuum.PhysicalShift
public import TodaNet.Direct
public import TodaNet.PairBase

/-! Move the redundant constant mode to threshold at any complex
parameter on the physical sheet. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
open Toda.SimpleNet (Seed)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

open Matrix Toda.Control
open Toda.Modal (modes nonsingular)
open Toda.Classical (wave)

def frequency (m : ℝ) (z : ℂ) (b : ZMod h) := if b = 0 then (0:ℂ) else rate m b z

def reference (h : ℕ) [NeZero h] (m : ℝ) (z : ℂ) : Matrix (ZMod h) (ZMod h) ℂ :=
  Matrix.of fun i j => Physical.free h m i j + z/h

theorem eigen (m : ℝ) (z : ℂ) (b i : ZMod h) :
    ∑ j, reference h m z i j * wave b j =
      (z + frequency m z b ^ 2) * wave b i := by
  simp only [reference,Matrix.of_apply,add_mul (Physical.free h m i _) _ _,Finset.sum_add_distrib,
    Physical.eigen,← Finset.mul_sum]
  by_cases hb : b = 0
  · subst b
    have n : (h:ℂ) ≠ 0 := by exact_mod_cast NeZero.ne h
    simp [frequency,particleMass,Toda.Classical.angle,wave,ZMod.card,div_mul_cancel₀ _ n]
  · have w : ∑ j, wave b j = 0 := Toda.Classical.wave_mem hb
    rw [w,mul_zero,add_zero,frequency,ite_eq_right hb,← sub_eq_iff_eq_add.mp (dispersion m b z)]

theorem reference_eq (h : ℕ) [NeZero h] (m : ℝ) (z : ℂ) :
    (modes h)⁻¹ * reference h m z * modes h =
      diagonal (fun b => z + frequency m z b ^ 2) := by
  let D : Matrix (ZMod h) (ZMod h) ℂ := diagonal fun b => z + frequency m z b ^ 2
  have e : reference h m z * modes h = modes h * D := by
    ext i b
    unfold D
    rw [Matrix.mul_apply,mul_diagonal,mul_comm (modes h i b)]
    exact eigen m z b i
  rw [Matrix.mul_assoc,e,← Matrix.mul_assoc,nonsing_inv_mul _ (nonsingular h),one_mul]

theorem dimension (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m)
    (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) :
    LeftBound (lifted m a ξ z) z (Fintype.card (Particle h)) := by
  have pos (b : ZMod h) (hb : b ≠ 0) : 0 < (rate m b z).re := PairNet.positive hs ⟨b,hb⟩
  have card : Fintype.card (Closed (frequency (h := h) m z)) = Fintype.card (Particle h) := by
    refine Fintype.card_congr (Equiv.subtypeEquivRight ?_)
    intro b
    by_cases hb : b = 0
    · simp [hb,frequency]
    simp [hb,frequency,pos b hb]
  rw [← card]
  have p : Potential (lifted m a ξ z) :=
    Physical.shift_potential (Physical.potential hm ha reg) (z/h)
  refine Modal.bound (mul_nonsing_inv _ (nonsingular h)) p
    (Modal.exponential ?_ (reference_eq h m z)) ?_
  · obtain ⟨C,d,hc,hd,ev⟩ := Physical.exponential hm ha reg
    exact ⟨C,d,hc,hd,by simpa only [lifted,reference,Matrix.of_apply,add_sub_add_right_eq_sub] using ev⟩
  · intro i
    by_cases e : i = 0
    · simp [frequency,e]
    simp [frequency,e,(pos i e).le]

end Toda.Net
