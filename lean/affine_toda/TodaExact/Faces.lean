module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Positivity

/-! Symmetric-gauge A₂ face weights. Each ratio of brackets is written as a
ratio of sines, cancelling the common denominator. The forward and reverse
processes use the same choice of square root at each height. -/

@[expose] public section
noncomputable section
open Complex
open scoped Real ComplexConjugate
namespace Toda.RSOS

variable {H : Type*}

/-- One branch for all heights, including negative dimensions. -/
def perHeight (D : H → ℝ) (a : H) : ℂ :=
  if 0 ≤ D a then (Real.sqrt (D a) : ℂ) else (Real.sqrt (-D a) : ℂ) * I

theorem perHeight_sq (D : H → ℝ) (a : H) : perHeight D a ^ 2 = (D a : ℂ) := by
  unfold perHeight
  split
  next h => rw [← ofReal_pow, Real.sq_sqrt h]
  next h =>
    rw [mul_pow, I_sq, ← ofReal_pow, Real.sq_sqrt (by linarith), ofReal_neg]
    ring

def gauge (s : H → ℂ) (a b c d : H) := s b * s d / (s a * s c)

theorem gauge_swap (s : H → ℂ) (a b c d : H) : gauge s a b c d = gauge s a d c b := by
  unfold gauge
  rw [mul_comm (s b)]

variable {D : H → ℝ} {s : H → ℂ} {a b c d : H}

theorem real_root (hs : s a ^ 2 = (D a : ℂ)) (ha : 0 < D a) : conj (s a) = s a := by
  have e : s a ^ 2 = (Real.sqrt (D a) : ℂ)^2 := by rw [hs, ← ofReal_pow, Real.sq_sqrt ha.le]
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp e with e | e <;> simp [e]

theorem negative_face (hs : ∀ i, s i ^ 2 = (D i : ℂ))
    (h : D a * D b * D c * D d < 0) :
    conj (gauge s a b c d) = -gauge s a b c d ∧ gauge s a b c d ≠ 0 := by
  have neg : D b * D d / (D a * D c) < 0 := by
    rw [div_neg_iff]
    rw [show D a * D b * D c * D d = D b * D d * (D a * D c) by ring, mul_neg_iff] at h
    exact h
  let x := -(D b * D d / (D a * D c))
  have xpos : 0 < x := neg_pos.mpr neg
  have e : gauge s a b c d ^ 2 = ((Real.sqrt x : ℂ) * I)^2 := by
    rw [gauge, div_pow, mul_pow, mul_pow, hs, hs, hs, hs, mul_pow, I_sq,
      ← ofReal_pow, Real.sq_sqrt xpos.le]
    simp [x]
  have ne : (Real.sqrt x : ℂ) * I ≠ 0 :=
    mul_ne_zero (ofReal_ne_zero.mpr (Real.sqrt_pos.2 xpos).ne') I_ne_zero
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp e with e | e <;> simp [e, ne]

/-- The parameter γ is π(p'−p)/p. -/
def sine (γ : ℝ) (u : ℂ) := Complex.sin (γ * u)
def spectral (θ : ℂ) := ((3 / (2 * Real.pi) : ℝ) : ℂ) * θ * I
def crossed (u : ℂ) := -(3/2) - u

theorem spectral_conj (θ : ℂ) : conj (spectral θ) = spectral (-conj θ) := by
  simp only [spectral, map_mul, conj_ofReal, conj_I, mul_neg, neg_mul]

theorem spectral_nonzero (γ θ : ℝ) (hγ : 0 < γ) (hθ : θ ≠ 0) :
    sine γ (spectral θ) ≠ 0 := by
  unfold sine spectral
  rw [← mul_assoc, ← ofReal_mul, ← ofReal_mul, sin_mul_I, ← ofReal_sinh]
  apply mul_ne_zero _ I_ne_zero
  rw [ofReal_ne_zero, Ne, Real.sinh_eq_zero]
  exact mul_ne_zero hγ.ne' (mul_ne_zero (by positivity) hθ)

theorem sine_conj (γ : ℝ) (u : ℂ) : conj (sine γ u) = sine γ (conj u) := by
  simp [sine, ← sin_conj]

/-- A diagonal path either repeats a colour or has real shifted difference A. -/
def diagWeight (γ : ℝ) (col : Option ℝ) (u : ℂ) : ℂ :=
  match col with
  | none => sine γ (1 + u) / sine γ 1
  | some A => sine γ (A - u) / sine γ A

theorem diag_conj (γ : ℝ) (col : Option ℝ) (u : ℂ) :
    conj (diagWeight γ col u) = diagWeight γ col (conj u) := by
  cases col <;> simp [diagWeight, sine_conj]

variable [DecidableEq H]

/-- Only evaluated on pairs of admissible paths. -/
def direct (γ : ℝ) (s : H → ℂ) (col : H → H → H → Option ℝ)
    (a b c d : H) (u : ℂ) :=
  if b = d then diagWeight γ (col a b c) u
  else gauge s a b c d * sine γ u / sine γ 1

theorem direct_conj (γ : ℝ) (col : H → H → H → Option ℝ) (u : ℂ)
    (ha : conj (s a) = s a) (hb : conj (s b) = s b)
    (hc : conj (s c) = s c) (hd : conj (s d) = s d) :
    conj (direct γ s col a b c d u) = direct γ s col a d c b (conj u) := by
  by_cases e : b = d
  · subst d
    simp [direct, diag_conj]
  simp only [direct, ite_eq_right e, ite_eq_right (Ne.symm e), map_div₀, map_mul, sine_conj, map_one]
  simp [gauge, ha, hb, hc, hd, mul_comm (s b)]

/-- True denotes the conjugate representation. The two mixed sectors have
opposite rotations of the face, both with v ↦ −3/2−v. -/
def weight (γ : ℝ) (s : H → ℂ) (col : H → H → H → Option ℝ)
    (A B : Bool) (a b c d : H) (u : ℂ) :=
  match A, B with
  | false, false => direct γ s col a b c d u
  | true, true => direct γ s col c d a b u
  | true, false => gauge s a b c d * direct γ s col b c d a (crossed u)
  | false, true => gauge s a b c d * direct γ s col d a b c (crossed u)

theorem weight_conj (γ : ℝ) (col : H → H → H → Option ℝ) (u : ℂ)
    (A B : Bool) (ha : conj (s a) = s a) (hb : conj (s b) = s b)
    (hc : conj (s c) = s c) (hd : conj (s d) = s d) :
    conj (weight γ s col A B a b c d u) = weight γ s col B A a d c b (conj u) := by
  have swap : conj (gauge s a b c d) = gauge s a d c b := by
    simp [gauge, ha, hb, hc, hd, mul_comm (s b)]
  have cross : conj (crossed u) = crossed (conj u) := by simp [crossed, map_ofNat]
  cases A <;> cases B
  · exact direct_conj γ col u ha hb hc hd
  · rw [weight, weight, map_mul, swap, direct_conj γ col _ hd ha hb hc, cross]
  · rw [weight, weight, map_mul, swap, direct_conj γ col _ hb hc hd ha, cross]
  · exact direct_conj γ col u hc hd ha hb

def amplitude (γ : ℝ) (s : H → ℂ) (col : H → H → H → Option ℝ)
    (σ : ℂ → ℂ) (A B : Bool) (a b c d : H) (θ : ℂ) :=
  σ θ * weight γ s col A B a b c d (spectral θ)

theorem hermitian_analytic (γ : ℝ) (col : H → H → H → Option ℝ)
    (σ τ : ℂ → ℂ) (A B : Bool) (θ : ℂ) (hσ : conj (σ θ) = τ (-conj θ))
    (hs : ∀ i, s i ^ 2 = (D i : ℂ))
    (ha : 0 < D a) (hb : 0 < D b) (hc : 0 < D c) (hd : 0 < D d) :
    conj (amplitude γ s col σ A B a b c d θ) =
      amplitude γ s col τ B A a d c b (-conj θ) := by
  rw [amplitude, amplitude, map_mul, hσ, weight_conj γ col _ A B
    (real_root (hs a) ha) (real_root (hs b) hb) (real_root (hs c) hc)
    (real_root (hs d) hd), spectral_conj]

theorem bad_entry (γ : ℝ) (col : H → H → H → Option ℝ)
    (σ τ : ℂ → ℂ) (θ : ℝ) (hσ : conj (σ θ) = τ (-θ)) (hreg : σ θ ≠ 0)
    (hγ : 0 < γ) (hden : Real.sin γ ≠ 0) (hθ : θ ≠ 0)
    (hs : ∀ i, s i ^ 2 = (D i : ℂ))
    (h : D a * D b * D c * D d < 0) (hne : b ≠ d) :
    let z := amplitude γ s col σ false false a b c d θ
    let w := amplitude γ s col τ false false a d c b (-θ)
    conj z = -w ∧ z ≠ 0 := by
  have hg := negative_face hs h
  have den : sine γ 1 ≠ 0 := by simpa [sine, ← ofReal_sin] using hden
  dsimp only [amplitude, weight, direct]
  rw [ite_eq_right hne, ite_eq_right (Ne.symm hne), map_mul, hσ, map_div₀, map_mul, hg.1,
    sine_conj, sine_conj, map_one, spectral_conj, conj_ofReal, gauge_swap s a d c b]
  constructor
  · ring
  · exact mul_ne_zero hreg (div_ne_zero (mul_ne_zero hg.2 (spectral_nonzero γ θ hγ hθ)) den)

end Toda.RSOS
