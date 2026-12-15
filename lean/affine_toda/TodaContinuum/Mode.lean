module

public import TodaContinuum.Fourier
public import TodaContinuum.PhysicalPlane

/-! Shift only the constant Fourier mode to threshold. This allows the
same dimension estimate at *every* real energy, including negative energies. -/
@[expose] public section
noncomputable section
namespace Toda.Modal
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.Control Matrix
open Toda.Classical (wave particleMass wave_basis_independent)
open Toda.Regular (matrix Species)
open Toda.Cyclic (single)
variable {h : ℕ} [NeZero h] {m E : ℝ} {a : ZMod h} {ξ : ℂ}

def isolatedRate (m E : ℝ) (b : ZMod h) := if b = 0 then (0:ℂ) else rate m E b

def lifted (m : ℝ) (a : ZMod h) (ξ : ℂ) (E x : ℝ) (i j : ZMod h) :=
  matrix m a ξ x i j + (E:ℂ)/h

def reference (h : ℕ) [NeZero h] (m E : ℝ) : Matrix (ZMod h) (ZMod h) ℂ :=
  Matrix.of fun i j => Physical.free h m i j + (E:ℂ)/h

theorem eigen (m E : ℝ) (b i : ZMod h) :
    ∑ j, reference h m E i j * wave b j =
      ((E:ℂ) + isolatedRate m E b ^ 2) * wave b i := by
  simp only [reference,Matrix.of_apply,add_mul (Physical.free h m i _) _ _,Finset.sum_add_distrib,Physical.eigen,← Finset.mul_sum]
  by_cases hb : b = 0
  · subst b
    have n : (h:ℂ) ≠ 0 := by exact_mod_cast NeZero.ne h
    simp [isolatedRate,particleMass,Toda.Classical.angle,wave,ZMod.card,div_mul_cancel₀ _ n]
  · have w : ∑ j, wave b j = 0 := Toda.Classical.wave_mem hb
    rw [w,mul_zero,add_zero,isolatedRate,ite_eq_right hb,dispersion]

theorem reference_eq (h : ℕ) [NeZero h] (m E : ℝ) :
    (modes h)⁻¹ * reference h m E * modes h =
      diagonal (fun b => (E:ℂ) + isolatedRate m E b ^ 2) := by
  let D : Matrix (ZMod h) (ZMod h) ℂ := diagonal fun b => (E:ℂ) + isolatedRate m E b ^ 2
  have e : reference h m E * modes h = modes h * D := by
    ext i b
    unfold D
    rw [Matrix.mul_apply,mul_diagonal,mul_comm (modes h i b)]
    exact eigen m E b i
  rw [Matrix.mul_assoc,e,← Matrix.mul_assoc,nonsing_inv_mul _ (nonsingular h),one_mul]

theorem count_lifted (h : ℕ) [NeZero h] (m E : ℝ) :
    Fintype.card (Closed (isolatedRate (h := h) m E)) = Fintype.card (Species h m E) := by
  refine Fintype.card_congr (Equiv.subtypeEquivRight ?_)
  intro b
  by_cases e : b = 0 <;> simp [isolatedRate,e,(sign m E b).2]

theorem left_lifted (hm : 0 < m) (ha : a ≠ 0) (E : ℝ)
    (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) (p : Potential (lifted m a ξ E)) :
    LeftBound (lifted m a ξ E) E (Fintype.card (Species h m E)) := by
  rw [← count_lifted h m E]
  refine bound (mul_nonsing_inv _ (nonsingular h)) p (exponential ?_ (reference_eq h m E)) ?_
  · obtain ⟨C,d,hc,hd,ev⟩ := Physical.exponential hm ha reg
    exact ⟨C,d,hc,hd,by simpa only [lifted,reference,Matrix.of_apply,add_sub_add_right_eq_sub] using ev⟩
  · intro i
    by_cases e : i = 0 <;> simp [isolatedRate,e,(sign m E i).1]

end Toda.Modal
