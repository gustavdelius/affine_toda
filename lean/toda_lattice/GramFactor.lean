import Pivots
open Real Finset
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.OS.Gram

def pivot (K : Kernel) (l : ℕ) := pick (residual K l) l
def value (K : Kernel) (l : ℕ) := diag (residual K l) (pivot K l)
def entry (K : Kernel) (i l : ℕ) :=
  row (residual K l) (pivot K l) i / √|value K l|
def polarity (K : Kernel) (l : ℕ) : ℝ := if value K l < 0 then -1 else 1

theorem one_step (K : Kernel) (i j l : ℕ) :
    residual K (l+1) i j + polarity K l * entry K i l * entry K j l =
    residual K l i j := by
  have he : polarity K l * value K l = |value K l| := by
    unfold polarity
    split
    · rw [neg_one_mul,abs_of_neg (by assumption)]
    · rw [one_mul,abs_of_nonneg (by linarith)]
  change residual K l i j - row (residual K l) (pivot K l) i *
    row (residual K l) (pivot K l) j / value K l + _ = _
  rw [entry,entry,mul_assoc (polarity K l),div_mul_div_comm,← sq (√|value K l|),Real.sq_sqrt (abs_nonneg _),← he]
  by_cases h : value K l = 0
  · simp [h]
  have hp : polarity K l ≠ 0 := by unfold polarity; split <;> norm_num
  rw [← mul_div_assoc (polarity K l),mul_div_mul_left _ _ hp,sub_add_cancel]

theorem telescope (K : Kernel) (i j l : ℕ) :
    residual K l i j + ∑ t ∈ range l, polarity K t * entry K i t * entry K j t = K i j := by
  induction l with
  | zero => simp [residual]
  | succ l ih =>
    rw [sum_range_succ,add_comm (∑ t ∈ range l, polarity K t * entry K i t * entry K j t),← add_assoc,one_step,ih]

variable {K : Kernel} (h : ∀ i j, K i j = K j i)
include h

theorem later_zero (p : Pivot) {l : ℕ} (hz : ∀ x, row (residual K l) p x = 0)
    {k : ℕ} (hk : l ≤ k) : ∀ x, row (residual K k) p x = 0 := by
  induction k, hk using Nat.le_induction with
  | base => exact hz
  | succ k _ ih => exact pass (residual_symm h k) ih _

theorem combination (p : Pivot) (k : ℕ) :
    entry K p.i k + p.c * entry K p.j k =
    (row (residual K k) p (pivot K k).i +
      (pivot K k).c * row (residual K k) p (pivot K k).j) / √|value K k| := by
  simp only [entry,row]
  have hh := residual_symm h k
  rw [hh (pivot K k).i p.i,hh (pivot K k).j p.i,hh (pivot K k).i p.j,hh (pivot K k).j p.j]
  ring

theorem finite_row (i : ℕ) {k : ℕ} (hk : 2*i+2 ≤ k) : entry K i k = 0 := by
  have hz := later_zero h (unit i) (l := 2*i+2)
    (fun x => by rw [unit_row]; exact row_zero h i x) hk
  have he := combination h (unit i) k
  rw [hz,hz] at he
  simpa [unit] using he

theorem pivot_tail {l : ℕ} (hl : value K l ≠ 0) {k : ℕ} (hk : l < k) :
    entry K (pivot K l).i k + (pivot K l).c * entry K (pivot K l).j k = 0 := by
  have hz := later_zero h (pivot K l) (l := l+1)
    (killed (residual K l) (pivot K l) hl) hk
  rw [combination h,hz,hz,mul_zero,add_zero,zero_div]

theorem pivot_head {l : ℕ} (hl : value K l ≠ 0) :
    entry K (pivot K l).i l + (pivot K l).c * entry K (pivot K l).j l ≠ 0 := by
  rw [combination h]
  exact div_ne_zero hl (Real.sqrt_pos.2 (abs_pos.mpr hl)).ne'

end Toda.OS.Gram
