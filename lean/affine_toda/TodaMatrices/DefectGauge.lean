module

public import TodaClassical.Roots
public import Mathlib.Analysis.Complex.Trigonometric
public import Mathlib.Tactic.FieldSimp

/-! eq-dc-gauge as identities acting on arbitrary cyclic columns. The jet
p is (b/2)∂φ, q is (b/2)∂ψ in the direction of the equation under study.
u and v stand for the exponential square roots of g and f respectively. -/
@[expose] public section
noncomputable section
namespace Toda.Defect
open Complex
variable {h : ℕ}
abbrev Col (h : ℕ) := ZMod h → ℂ

def uRoot (b : ℂ) (x y : Col h) (j : ZMod h) := exp (b/2*(x j-y j))
def vRoot (b : ℂ) (x y : Col h) (j : ZMod h) := exp (b/2*(y j-x (j+1)))
def left (u v : Col h) (j : ZMod h) := u j*v j
def right (u v : Col h) (j : ZMod h) := u (j+1)*v j

theorem lax_coefficients (b : ℂ) (x y : Col h) (j : ZMod h) :
    left (uRoot b x y) (vRoot b x y) j = exp (b/2*(x j-x (j+1))) ∧
    right (uRoot b x y) (vRoot b x y) j = exp (b/2*(y j-y (j+1))) := by
  unfold left right uRoot vRoot
  constructor <;> rw [← exp_add] <;> congr 1 <;> ring

def ap (m l : ℂ) (p a w : Col h) (j : ZMod h) := p j*w j + m*l*a j*w (j+1)
def am (m l : ℂ) (p a w : Col h) (j : ZMod h) := -p j*w j - m/l*a (j-1)*w (j-1)
def L (σ l : ℂ) (u v w : Col h) (j : ZMod h) := u j*w j + σ/l*v (j-1)*w (j-1)
def M (σ l : ℂ) (u v w : Col h) (j : ZMod h) := u j*w j - l/σ*v j*w (j+1)
def du (u p q : Col h) (j : ZMod h) := (p j-q j)*u j
def dv (v p q : Col h) (j : ZMod h) := (q j-p (j+1))*v j

def gap (c : ℂ) (v p q : Col h) (j : ZMod h) :=
  2*(p j-q j) + c*(v j^2-v (j-1)^2)
def step (c : ℂ) (u p q : Col h) (j : ZMod h) :=
  2*(q j-p (j+1)) + c*(u j^2-u (j+1)^2)

variable {l σ : ℂ} (m : ℂ) (u v p q w : Col h) (j : ZMod h)

/-- I₋, plus direction. Only degree zero survives. -/
theorem L_plus (hl : l ≠ 0) (σ : ℂ) :
    L σ l (du u p q) (dv v p q) w j -
    (L σ l u v (ap m l q (right u v) w) j - ap m l p (left u v) (L σ l u v w) j)
    = u j*w j*gap (m*σ) v p q j := by
  simp only [L, du, dv, left, right, ap, gap, sub_add_cancel, add_sub_cancel_right]
  field_simp
  ring

/-- I₋, minus direction. Only degree −1 survives. -/
theorem L_minus (hl : l ≠ 0) (hs : σ ≠ 0) :
    L σ l (du u p q) (dv v p q) w j -
    (L σ l u v (am m l q (right u v) w) j - am m l p (left u v) (L σ l u v w) j)
    = σ/l*v (j-1)*w (j-1)*step (-(m/σ)) u p q (j-1) := by
  simp only [L, du, dv, left, right, am, step, sub_add_cancel]
  field_simp
  ring

/-- I₊ in scaled inverse form. Only degree one survives. -/
theorem M_plus (hs : σ ≠ 0) (l : ℂ) :
    M σ l (du u p q) (dv v p q) w j -
    (M σ l u v (ap m l p (left u v) w) j - ap m l q (right u v) (M σ l u v w) j)
    = -(l/σ)*v j*w (j+1)*step (m*σ) u p q j := by
  simp only [M, du, dv, left, right, ap, step]
  field_simp
  ring

/-- I₊ in scaled inverse form. Only degree zero survives. -/
theorem M_minus (hl : l ≠ 0) (hs : σ ≠ 0) :
    M σ l (du u p q) (dv v p q) w j -
    (M σ l u v (am m l p (left u v) w) j - am m l q (right u v) (M σ l u v w) j)
    = u j*w j*gap (-(m/σ)) v p q j := by
  simp only [M, du, dv, left, right, am, gap, sub_add_cancel, add_sub_cancel_right]
  field_simp
  ring

/-- Freezing takes the half-sum of the two jet equations. It requires no
spatial derivative of the defect matrix at the point. -/
theorem freeze (dt dx P Q : ℂ) (plus : dt+dx=P) (minus : dt-dx=Q) :
    dt=(P+Q)/2 := by
  rw [← plus, ← minus]
  ring

end Toda.Defect
