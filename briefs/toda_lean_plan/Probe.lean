/- Independent feasibility checks for the plan. Run with Lean 4.35.0. -/
set_option autoImplicit false
namespace TodaProbe

variable {F : Type} [Lean.Grind.Field F]

def block (t a : F) := (a*t-1)/(t-a)

-- With t = exp θ, a = exp (iπx/h), u = exp (iπs/h).
theorem shift (t a u : F) (hu : u ≠ 0) :
    block (t*u) a * block (t/u) a = block t (a*u) * block t (a/u) := by
  have scale (x y : F) : x / y = (x*u)/(y*u) := by
    simp only [Lean.Grind.Field.div_eq_mul_inv, Lean.Grind.Field.inv_mul]
    grind
  unfold block
  rw [scale (a*(t/u)-1), scale (a/u*t-1)]
  rw [show (a*(t/u)-1)*u = a*t-u by grind,
      show (t/u-a)*u = t-a*u by grind,
      show (a/u*t-1)*u = a*t-u by grind,
      show (t-a/u)*u = t*u-a by grind,
      show a*(t*u) = a*u*t by grind]
  simp only [Lean.Grind.Field.div_eq_mul_inv]
  grind

-- A cyclic pair of neighbours, E times a root-of-unity power absorbed into y.
theorem hirota (y w : F) (hw : w ≠ 0) :
    (1+y)^2 - (1+y/w)*(1+y*w) = (2-w-w⁻¹)*y := by
  grind

-- Nontrivial 2 by 2 sector of the braided six-vertex matrix, before division.
theorem middle (q z : F) :
    let d := q^2-1
    let b := q*(1-z)
    let c := (z*q^2-1)*(q^2-z)
    d*(z*d) + (-b)*b = c ∧ d*b + (-b)*d = 0 ∧
    (-b)*(z*d) + (z*d)*b = 0 ∧ (-b)*b + (z*d)*d = c := by
  grind

-- Determinant of the odd-vacuum matching equations on the mass shell.
theorem oddDet (g k m s : F) (hs : s ≠ 0) (disp : k^2 = g^2 + m^2) :
    (g+k-m*s)*(g+k-m/s) - (-g+k-m*s)*(g-k+m/s) =
      4*k^2-2*k*m*(s+s⁻¹) := by
  grind

-- Abstract the floor sequence j ↦ ⌊s*j/p⌋.  The range and endpoint
-- hypotheses still have to be established for the concrete sequence.
theorem rsosSteps (p s : Nat) (f : Nat → Nat) (hp : 4 ≤ p)
    (h₁ : f 1 = 0) (h₂ : f (p-1) + 1 = s)
    (step : ∀ j, 1 ≤ j → j ≤ p-2 → f (j+1) = f j ∨ f (j+1) = f j + 1)
    (parity : ∀ j, 1 ≤ j → j ≤ p-3 → f (j+2) % 2 = f j % 2) :
    s = 1 ∨ s = p-1 := by
  have h (j : Nat) (lo : 1 ≤ j) (hi : j ≤ p-2) :
      (f 2 = 0 ∧ f j = 0 ∧ f (j+1) = 0) ∨
      (f 2 = 1 ∧ f j = j-1 ∧ f (j+1) = j) := by
    induction j with
    | zero => omega
    | succ i ih =>
      by_cases h : i = 0
      · subst i
        change (f 2 = 0 ∧ f 1 = 0 ∧ f 2 = 0) ∨ (f 2 = 1 ∧ f 1 = 0 ∧ f 2 = 1)
        have hstep : f 2 = f 1 ∨ f 2 = f 1 + 1 := step 1 (by omega) (by omega)
        omega
      · have prev := ih (by omega) (by omega)
        have par := parity i (by omega) (by omega)
        have st := step (i+1) (by omega) hi
        simp only [Nat.add_assoc, show (1:Nat)+1 = 2 by rfl] at st ⊢
        omega
  have last := h (p-2) (by omega) (by omega)
  rw [show p-2+1 = p-1 by omega] at last
  omega

end TodaProbe

#print axioms TodaProbe.shift
#print axioms TodaProbe.hirota
#print axioms TodaProbe.middle
#print axioms TodaProbe.oddDet
#print axioms TodaProbe.rsosSteps
