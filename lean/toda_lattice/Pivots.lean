import DiagonalTrace
open Real Finset
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.OS.Gram

abbrev Kernel := ℕ → ℕ → ℝ

structure Pivot where
  i : ℕ
  j : ℕ
  c : ℝ

def row (K : Kernel) (p : Pivot) (x : ℕ) := K p.i x + p.c * K p.j x
def diag (K : Kernel) (p : Pivot) := row K p p.i + p.c * row K p p.j
def reduceAt (K : Kernel) (p : Pivot) : Kernel :=
  fun x y => K x y - row K p x * row K p y / diag K p

def unit (i : ℕ) : Pivot := ⟨i,i,0⟩

theorem unit_row (K : Kernel) (i x : ℕ) : row K (unit i) x = K i x := by simp [row,unit]

theorem symmetric {K : Kernel} (h : ∀ i j, K i j = K j i) (p : Pivot) (i j : ℕ) :
    reduceAt K p i j = reduceAt K p j i := by rw [reduceAt,reduceAt,h i j,mul_comm]

theorem row_next (K : Kernel) (p q : Pivot) (z : ℕ) :
    row (reduceAt K p) q z = row K q z -
      (row K p q.i + q.c * row K p q.j) * row K p z / diag K p := by
  simp only [row,reduceAt]
  ring

theorem killed (K : Kernel) (p : Pivot) (h : diag K p ≠ 0) (z : ℕ) :
    row (reduceAt K p) p z = 0 := by
  rw [row_next,← diag,mul_div_cancel_left₀ _ h,sub_self]

theorem pass {K : Kernel} (h : ∀ i j, K i j = K j i) {q : Pivot}
    (hz : ∀ x, row K q x = 0) (p : Pivot) (z : ℕ) : row (reduceAt K p) q z = 0 := by
  have he : row K p q.i + q.c * row K p q.j = row K q p.i + p.c * row K q p.j := by
    unfold row
    rw [h p.i q.i,h p.j q.i,h p.i q.j,h p.j q.j]
    ring
  rw [row_next,he,hz,hz,hz]
  ring

/-- In the isotropic case choose a partner before eliminating row i. -/
theorem partner {K : Kernel} (h : ∀ i j, K i j = K j i) (i : ℕ) :
    ∃ p : Pivot, (∀ x, reduceAt K p i x = 0) ∨ reduceAt K p i i ≠ 0 := by
  by_cases hi : K i i = 0
  · by_cases hz : ∀ j, K i j = 0
    · refine ⟨unit i,Or.inl fun x => ?_⟩
      simp [reduceAt,unit_row,hz]
    push Not at hz
    obtain ⟨j,hj⟩ := hz
    have step (c : ℝ) (hc : c ≠ 0) (hd : 2*K i j+c*K j j ≠ 0) :
        reduceAt K ⟨i,j,c⟩ i i ≠ 0 := by
      have he : diag K ⟨i,j,c⟩ = c*(2*K i j+c*K j j) := by
        simp only [diag,row,hi,h j i]; ring
      rw [reduceAt,hi,he,zero_sub,neg_ne_zero]
      have hr : row K ⟨i,j,c⟩ i ≠ 0 := by simp [row,hi,h j i,hc,hj]
      exact div_ne_zero (mul_ne_zero hr hr) (mul_ne_zero hc hd)
    by_cases hb : 2*K i j+1*K j j = 0
    · exact ⟨⟨i,j,-1⟩,Or.inr (step (-1) (by norm_num) (by intro hh; apply hj; linarith))⟩
    exact ⟨⟨i,j,1⟩,Or.inr (step 1 one_ne_zero hb)⟩
  have hd : diag K (unit i) ≠ 0 := by simpa [diag,unit,row] using hi
  exact ⟨unit i,Or.inl fun x => by simpa only [unit_row] using killed K (unit i) hd x⟩

open scoped Classical in
def pick (K : Kernel) (l : ℕ) : Pivot :=
  if l % 2 = 0 then
    if h : ∀ i j, K i j = K j i then (partner h (l/2)).choose else unit (l/2)
  else unit (l/2)

def residual (K : Kernel) : ℕ → Kernel
  | 0 => K
  | l+1 => reduceAt (residual K l) (pick (residual K l) l)

variable {K : Kernel} (h : ∀ i j, K i j = K j i)
include h

theorem residual_symm (l : ℕ) : ∀ i j, residual K l i j = residual K l j i := by
  induction l with
  | zero => exact h
  | succ l ih => exact symmetric ih _

theorem row_zero (i : ℕ) : ∀ x, residual K (2*i+2) i x = 0 := by
  let A := residual K (2*i)
  let B := residual K (2*i+1)
  have ha := residual_symm h (2*i)
  have hp : pick A (2*i) = (partner ha i).choose := by
    rw [pick,ite_eq_left (by omega),dite_eq_left ha]
    exact congrArg (fun r => (partner ha r).choose) (show 2*i/2=i by omega)
  have hB : B = reduceAt A (partner ha i).choose := by
    change reduceAt A (pick A (2*i)) = _
    rw [hp]
  have hq : pick B (2*i+1) = unit i := by
    rw [pick,ite_eq_right (by omega),show (2*i+1)/2=i by omega]
  intro x
  change reduceAt B (pick B (2*i+1)) i x = 0
  rw [hq]
  have hb : (∀ y, B i y = 0) ∨ B i i ≠ 0 := by rw [hB]; exact (partner ha i).choose_spec
  rcases hb with hz|hn
  · simp [reduceAt,unit_row,hz]
  have hd : diag B (unit i) ≠ 0 := by simpa [diag,unit,row] using hn
  simpa only [unit_row] using killed B (unit i) hd x

end Toda.OS.Gram
