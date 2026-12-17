module

public import TodaContinuum.Series
public import TodaResolvent.PaisKernel

/-! Triangular elimination with a discretized integral in the source
term. The cell masses are absorbed in the columns. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm

variable {α C : Type*} [Fintype C] {n : ℕ}

def conv (x : Fin n → α) (w : Fin n → ℝ) (f g : α → ℂ) :=
  ∑ i, (w i : ℂ) * (f (x i) * g (x i))

def modified (L : α → α → ℂ) (Y : α → C → ℂ) (Q : C → α → ℂ)
    (x : Fin n → α) (w : Fin n → ℝ) (s t : α) :=
  L s t + ∑ c, (Y s c + conv x w (L s) (fun v => Y v c)) * Q c t

def channel (Y : α → C → ℂ) (Q : C → α → ℂ)
    (x : Fin n → α) (w : Fin n → ℝ) : Matrix C C ℂ :=
  Matrix.of fun b c => conv x w (Q b) (fun v => Y v c)

omit [Fintype C] in
theorem triangular {L : α → α → ℂ} (r : α → ℝ) (strict : ∀ x y, r x ≤ r y → L x y = 0)
    (x : Fin n → α) (w : Fin n → ℝ) :
    (1 + Minor.weighted (sample L x) w).det = 1 := by
  apply Jost.det_triangular (κ := fun i => (r (x i) : ℂ))
  constructor
  · intro i
    simp [Minor.weighted,sample,strict _ _ le_rfl]
  · intro i j h ne
    by_contra! hr
    exact ne (by simp [h,Minor.weighted,sample,strict _ _ hr])

theorem finite_split [DecidableEq C] {L : α → α → ℂ}
    (r : α → ℝ) (strict : ∀ x y, r x ≤ r y → L x y = 0)
    (Y : α → C → ℂ) (Q : C → α → ℂ) (x : Fin n → α) (w : Fin n → ℝ) :
    (1 + Minor.weighted (sample (modified L Y Q x w) x) w).det =
      (1 + channel Y Q x w).det := by
  let A : Matrix (Fin n) C ℂ := Matrix.of fun i c => Y (x i) c
  let B : Matrix C (Fin n) ℂ := Matrix.of fun c i => (w i : ℂ) * Q c (x i)
  let T := Minor.weighted (sample L x) w
  have e : channel Y Q x w = B * A := by
    ext b c
    simp only [channel,Matrix.of_apply,conv,Matrix.mul_apply,A,B,mul_assoc]
  have p : Minor.weighted (sample (modified L Y Q x w) x) w = T + ((1 + T) * A) * B := by
    rw [Matrix.add_mul,Matrix.one_mul]
    ext i j
    simp only [T,Minor.weighted,Matrix.of_apply,sample,modified,add_mul,Finset.sum_mul,
      Matrix.add_apply,Matrix.mul_apply,A,B,conv]
    simp only [mul_left_comm,mul_comm]
  rw [p,← add_assoc,Matrix.mul_assoc]
  have t : (1 + T).det = 1 := triangular r strict x w
  rw [show 1 + T + (1 + T) * (A * B) = (1 + T) * (1 + A * B) by
    rw [Matrix.mul_add,Matrix.mul_one],Matrix.det_mul,t,one_mul,
    Matrix.det_one_add_mul_comm,e]

end Toda.SplitDet
