module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

@[expose] public section

/-! Sign and admissibility in prp-rsos-kinks. Here r = p' - p. -/
noncomputable section
open Real
open scoped Real
namespace Toda.RSOS

abbrev Height := ℕ × ℕ

def allowed (p : ℕ) (a : Height) : Prop := a.1 + a.2 + 3 ≤ p

def step (a b : Height) : Prop :=
  (b.1 = a.1 + 1 ∧ b.2 = a.2) ∨
  (b.1 + 1 = a.1 ∧ b.2 = a.2 + 1) ∨
  (b.1 = a.1 ∧ b.2 + 1 = a.2)

def face (p : ℕ) (a b c d : Height) : Prop :=
  b ≠ d ∧ allowed p a ∧ allowed p b ∧ allowed p c ∧ allowed p d ∧
  step a b ∧ step b c ∧ step a d ∧ step d c

def qnum (p r j : ℕ) : ℝ := sin (π * r * j / p) / sin (π * r / p)

def qdim (p r : ℕ) (a : Height) : ℝ :=
  qnum p r (a.1+1) * qnum p r (a.2+1) * qnum p r (a.1+a.2+2) / qnum p r 2

def good (p r : ℕ) : Prop := r % p = 1 ∨ r % p = p - 1

variable {p r : ℕ}

private theorem rem_pos (hc : Nat.Coprime r p) {j : ℕ} (hj : 1 ≤ j) (jp : j < p) :
    0 < r*j % p := by
  by_contra! h
  have d : p ∣ r*j := Nat.dvd_of_mod_eq_zero (by omega)
  exact (Nat.not_dvd_of_pos_of_lt hj jp) (hc.symm.dvd_of_dvd_mul_left d)

/-- The sign is (-1) raised to the number of half-turns. -/
theorem sine_sign (hc : Nat.Coprime r p) {j : ℕ} (hj : 1 ≤ j) (jp : j < p) :
    ∃ t : ℝ, 0 < t ∧ sin (π * r * j / p) = (-1)^(r*j/p) * t := by
  have h : (0:ℝ) < p := by exact_mod_cast (show 0 < p by omega)
  have h₁ : (0:ℝ) < (↑(r*j % p) : ℝ) := by exact_mod_cast rem_pos hc hj jp
  have h₂ : (↑(r*j % p) : ℝ) < p := by exact_mod_cast Nat.mod_lt (r*j) (by omega : 0 < p)
  refine ⟨sin (π * (↑(r*j % p) : ℝ) / p), sin_pos_of_pos_of_lt_pi (by positivity)
    ((div_lt_iff₀ h).mpr (mul_lt_mul_of_pos_left h₂ pi_pos)), ?_⟩
  rw [← sin_add_nat_mul_pi]
  congr 1
  have e : (↑(r*j % p) : ℝ) + p * (↑(r*j / p) : ℝ) = (r : ℝ)*j := by
    exact_mod_cast Nat.mod_add_div (r*j) p
  rw [mul_assoc, ← e]
  field_simp

theorem sin_den_ne (hp : 4 ≤ p) (hc : Nat.Coprime r p) : sin (π * r / p) ≠ 0 := by
  obtain ⟨t, ht, e⟩ := sine_sign hc (j := 1) (by omega) (by omega)
  simp only [Nat.cast_one, mul_one] at e
  rw [e]
  exact mul_ne_zero (pow_ne_zero _ (by norm_num)) ht.ne'

theorem qnum_ne (hp : 4 ≤ p) (hc : Nat.Coprime r p) {j : ℕ} (hj : 1 ≤ j) (jp : j < p) :
    qnum p r j ≠ 0 := by
  obtain ⟨t, ht, e⟩ := sine_sign hc hj jp
  rw [qnum, e]
  exact div_ne_zero (mul_ne_zero (pow_ne_zero _ (by norm_num)) ht.ne') (sin_den_ne hp hc)

private theorem compare_sign (hp : 4 ≤ p) (hc : Nat.Coprime r p) {i j : ℕ}
    (hi : 1 ≤ i) (ip : i < p) (hj : 1 ≤ j) (jp : j < p) :
    0 < qnum p r i * qnum p r j ↔ (r*i/p)%2 = (r*j/p)%2 := by
  obtain ⟨x, hx, ex⟩ := sine_sign hc hi ip
  obtain ⟨y, hy, ey⟩ := sine_sign hc hj jp
  have h := sq_pos_of_ne_zero (sin_den_ne hp hc)
  rw [qnum, qnum, ex, ey, div_mul_div_comm, ← sq, div_pos_iff_of_pos_right h,
    mul_mul_mul_comm, ← pow_add, mul_pos_iff_of_pos_right (mul_pos hx hy),
    neg_one_pow_eq_pow_mod_two]
  by_cases e : (r*i/p + r*j/p)%2 = 0
  · rw [e, pow_zero]
    exact iff_of_true one_pos (by omega)
  · rw [show (r*i/p + r*j/p)%2 = 1 by omega, pow_one]
    exact iff_of_false (by norm_num) (by omega)

private theorem quotient (hp : 4 ≤ p) (r j : ℕ) :
    r*j/p = r%p*j/p + r/p*j := by
  have e : r*j = r%p*j + p*(r/p*j) := by
    rw [← mul_assoc, ← add_mul, Nat.mod_add_div]
  rw [e, Nat.add_mul_div_left _ _ (by omega)]

private theorem endpoint {s j : ℕ} (hj : 1 ≤ j) (jp : j < p) (hs : s = p-1) :
    s*j/p = j-1 := by
  subst s
  apply Nat.div_eq_of_lt_le
  · rw [Nat.sub_mul, Nat.sub_mul, one_mul, one_mul, mul_comm p]
    omega
  · rw [show j-1+1 = j by omega, Nat.sub_mul, one_mul, mul_comm p]
    have h : 0 < j*p := Nat.mul_pos hj (by omega)
    omega

private theorem parity_good (hp : 4 ≤ p) (hc : Nat.Coprime r p) (hg : good p r) {i j : ℕ}
    (hi : 1 ≤ i) (ip : i < p) (hj : 1 ≤ j) (jp : j < p) (h : i%2 = j%2) :
    0 < qnum p r i * qnum p r j := by
  rw [compare_sign hp hc hi ip hj jp, quotient hp r i, quotient hp r j]
  have ek : (r/p*i)%2 = (r/p*j)%2 := by rw [Nat.mul_mod, Nat.mul_mod (r/p) j, h]
  rcases hg with hs | hs
  · rw [hs, one_mul, one_mul, Nat.div_eq_of_lt ip, Nat.div_eq_of_lt jp, zero_add, zero_add, ek]
  · rw [endpoint hi ip hs, endpoint hj jp hs]
    omega

private theorem rsosSteps (p s : Nat) (f : Nat → Nat) (hp : 4 ≤ p)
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

/-- The step-two sign criterion exactly characterizes the two residues. -/
theorem signs_iff (hp : 4 ≤ p) (hc : Nat.Coprime r p) :
    (∀ j : ℕ, 1 ≤ j → j ≤ p-3 → 0 < qnum p r j * qnum p r (j+2)) ↔ good p r := by
  constructor
  · intro h
    have hs := Nat.mod_lt r (by omega : 0 < p)
    have h₀ : 0 < r%p := by
      simpa using rem_pos hc (j := 1) (by omega) (by omega)
    apply rsosSteps p (r%p) (fun j => r%p*j/p) hp
    · rw [mul_one, Nat.div_eq_of_lt hs]
    · rw [Nat.mul_comm (r%p), endpoint (by omega : 1 ≤ r%p) hs rfl]
      omega
    · intro j _ _
      rw [Nat.mul_succ, Nat.add_div (by omega : 0 < p), Nat.div_eq_of_lt hs, add_zero]
      split <;> omega
    · intro j hj jp
      have e := (compare_sign hp hc hj (by omega : j < p) (by omega : 1 ≤ j+2)
        (by omega : j+2 < p)).mp (h j hj jp)
      rw [quotient hp r j, quotient hp r (j+2), Nat.mul_add (r/p)] at e
      omega
  · intro h j hj jp
    exact parity_good hp hc h hj (by omega) (by omega) (by omega) (by omega)

/-- Pair up the four factors with indices of the same parity. -/
theorem qdim_pos (hp : 4 ≤ p) (hc : Nat.Coprime r p) (hg : good p r)
    {a : Height} (ha : allowed p a) : 0 < qdim p r a := by
  unfold allowed at ha
  unfold qdim
  rw [div_pos_iff, ← mul_pos_iff]
  have pair (i j : ℕ) (hi : 1 ≤ i) (ip : i < p) (hj : 1 ≤ j) (jp : j < p) (he : i%2 = j%2) :
      0 < qnum p r i * qnum p r j := parity_good hp hc hg hi ip hj jp he
  by_cases h : (a.1+1)%2 = (a.2+1)%2
  · rw [mul_assoc (_ * _)]
    exact mul_pos (pair _ _ (by omega) (by omega) (by omega) (by omega) h)
      (pair _ _ (by omega) (by omega) (by omega) (by omega) (by omega))
  · by_cases hx : (a.1+1)%2 = 0
    · rw [show ∀ w x y z : ℝ, w*x*y*z = (w*z)*(x*y) by intros; ring]
      exact mul_pos (pair _ _ (by omega) (by omega) (by omega) (by omega) (by omega))
        (pair _ _ (by omega) (by omega) (by omega) (by omega) (by omega))
    · rw [show ∀ w x y z : ℝ, w*x*y*z = (w*y)*(x*z) by intros; ring]
      exact mul_pos (pair _ _ (by omega) (by omega) (by omega) (by omega) (by omega))
        (pair _ _ (by omega) (by omega) (by omega) (by omega) (by omega))

theorem qnum_reflect (hp : 4 ≤ p) (r : ℕ) {j : ℕ} (hj : j ≤ p) :
    qnum p r (p-j) = -((-1 : ℝ)^r * qnum p r j) := by
  have h : (0:ℝ) < p := by exact_mod_cast (show 0 < p by omega)
  rw [qnum, qnum, Nat.cast_sub hj,
    show π * r * ((p:ℝ)-j) / p = r * π - π * r * j / p by field_simp,
    sin_nat_mul_pi_sub, neg_div, mul_div_assoc]

/-- A sign change away from the far wall. Reflect the last possible pair to (1,3). -/
theorem negative_pair (hp : 4 ≤ p) (hc : Nat.Coprime r p) (hg : ¬ good p r) :
    ∃ j : ℕ, 1 ≤ j ∧ j+4 ≤ p ∧ qnum p r j * qnum p r (j+2) < 0 := by
  have h5 : 5 ≤ p := by
    by_contra! h
    have d := rem_pos hc (j := 2) (by omega) (by omega)
    unfold good at hg
    obtain rfl : p = 4 := by omega
    omega
  have h := mt (signs_iff hp hc).mp hg
  push Not at h
  obtain ⟨j,hj,jp,h⟩ := h
  have hn := lt_of_le_of_ne h (mul_ne_zero (qnum_ne hp hc hj (by omega))
    (qnum_ne hp hc (by omega : 1 ≤ j+2) (by omega)))
  by_cases j4 : j+4 ≤ p
  · exact ⟨j, hj, j4, hn⟩
  · refine ⟨1, by omega, by omega, ?_⟩
    rw [show j+2 = p-1 by omega, show j = p-3 by omega,
      qnum_reflect hp r (by omega), qnum_reflect hp r (by omega), neg_mul_neg,
      mul_mul_mul_comm, ← sq, ← pow_mul, Nat.mul_comm r 2, pow_mul, neg_one_sq, one_pow,
      one_mul, mul_comm] at hn
    exact hn

theorem fundamental_face {j : ℕ} (hj : 1 ≤ j) (jp : j+4 ≤ p) :
    face p (j,0) (j+1,0) (j,1) (j-1,1) := by
  refine ⟨fun e => Nat.zero_ne_one (congrArg Prod.snd e), ?_⟩
  refine ⟨?_, ?_, ?_, ?_, Or.inl ⟨rfl, rfl⟩, Or.inr (Or.inl ⟨rfl, rfl⟩),
    Or.inr (Or.inl ⟨Nat.sub_add_cancel hj, rfl⟩), Or.inl ⟨(Nat.sub_add_cancel hj).symm, rfl⟩⟩
  all_goals unfold allowed
  all_goals omega

/-- The book's A equals j+1. Every cancelled quantum number is nonzero. -/
theorem face_product (hp : 4 ≤ p) (hc : Nat.Coprime r p) {j : ℕ} (hj : 1 ≤ j) :
    qdim p r (j,0) * qdim p r (j+1,0) * qdim p r (j,1) * qdim p r (j-1,1) =
      qnum p r j * qnum p r (j+2) *
        (qnum p r (j+1) * qnum p r (j+2) * qnum p r (j+3) / qnum p r 2)^2 := by
  have one : qnum p r 1 = 1 := by
    rw [qnum, Nat.cast_one, mul_one, div_self (sin_den_ne hp hc)]
  have two := qnum_ne hp hc (j := 2) (by omega) (by omega)
  simp only [qdim, Nat.add_zero, Nat.sub_add_cancel hj, one, Nat.reduceAdd]
  field_simp

/-- For the two prescribed endpoints, the two paths exhaust the block. -/
theorem two_paths {j : ℕ} (hj : 1 ≤ j) (jp : j+4 ≤ p) (x : Height) :
    (allowed p x ∧ step (j,0) x ∧ step x (j,1)) ↔ x = (j+1,0) ∨ x = (j-1,1) := by
  obtain ⟨u,v⟩ := x
  simp only [allowed, step, Prod.mk.injEq]
  omega

theorem bad_block (hp : 4 ≤ p) (hc : Nat.Coprime r p) (hg : ¬ good p r) :
    ∃ a b c d, face p a b c d ∧ qdim p r a * qdim p r b * qdim p r c * qdim p r d < 0 ∧
      ∀ x : Height, (allowed p x ∧ step a x ∧ step x c) ↔ x = b ∨ x = d := by
  obtain ⟨j,hj,jp,hn⟩ := negative_pair hp hc hg
  refine ⟨_, _, _, _, fundamental_face hj jp, ?_, two_paths hj jp⟩
  rw [face_product hp hc hj]
  apply mul_neg_of_neg_of_pos hn
  apply sq_pos_of_ne_zero
  apply div_ne_zero
  · apply mul_ne_zero
    · apply mul_ne_zero <;> exact qnum_ne hp hc (by omega) (by omega)
    · exact qnum_ne hp hc (by omega) (by omega)
  · exact qnum_ne hp hc (by omega) (by omega)

theorem bad_face (hp : 4 ≤ p) (hc : Nat.Coprime r p) (hg : ¬ good p r) :
    ∃ a b c d, face p a b c d ∧ qdim p r a * qdim p r b * qdim p r c * qdim p r d < 0 := by
  obtain ⟨a,b,c,d,f,h,_⟩ := bad_block hp hc hg
  exact ⟨a,b,c,d,f,h⟩

/-- Quantum numbers change by alternating signs under q ↦ −q. -/
theorem qnum_shift (hp : 4 ≤ p) (r j : ℕ) :
    qnum p (r+p) j = -((-1 : ℝ)^j * qnum p r j) := by
  have h : (0:ℝ) < p := by exact_mod_cast (show 0 < p by omega)
  rw [qnum, qnum, Nat.cast_add,
    show π * ((r:ℝ)+p) * j / p = π * r * j / p + j * π by field_simp,
    show π * ((r:ℝ)+p) / p = π * r / p + π by field_simp,
    sin_add_nat_mul_pi, sin_add_pi, div_neg, mul_div_assoc]

theorem qdim_shift (hp : 4 ≤ p) (r : ℕ) (a : Height) :
    qdim p (r+p) a = qdim p r a := by
  have e : (-1 : ℝ)^(a.1+1) * (-1)^(a.2+1) * (-1)^(a.1+a.2+2) = 1 := by
    rw [← pow_add, show a.1+1+(a.2+1) = a.1+a.2+2 by omega, ← sq, ← pow_mul,
      Nat.mul_comm _ 2, pow_mul, neg_one_sq, one_pow]
  simp only [qdim, qnum_shift hp, neg_one_sq, one_mul]
  rw [neg_mul_neg, mul_neg, neg_div_neg_eq]
  rw [show ∀ w x y z u v : ℝ, w*x*(y*z)*(u*v) = (w*y*u)*(x*z*v) by intros; ring, e, one_mul]

theorem qdim_pos_iff (hp : 4 ≤ p) (hc : Nat.Coprime r p) :
    (∀ a, allowed p a → 0 < qdim p r a) ↔ good p r := by
  refine ⟨?_, fun hg _ ha => qdim_pos hp hc hg ha⟩
  intro h
  by_contra hg
  obtain ⟨a,b,c,d,⟨_,ha,hb,hc',hd,_⟩,hn⟩ := bad_face hp hc hg
  exact hn.not_ge (mul_pos (mul_pos (mul_pos (h a ha) (h b hb)) (h c hc')) (h d hd)).le

theorem parameters {p' : ℕ} (h : p < p') (hc : Nat.Coprime p p') :
    Nat.Coprime (p'-p) p ∧ (good p (p'-p) ↔ p'%p = 1 ∨ p'%p = p-1) := by
  refine ⟨(Nat.coprime_sub_self_left h.le).mpr hc.symm, ?_⟩
  unfold good
  rw [← Nat.mod_eq_sub_mod h.le]

theorem dimensions_iff {p' : ℕ} (hp : 4 ≤ p) (h : p < p') (hc : Nat.Coprime p p') :
    (∀ a, allowed p a → 0 < qdim p (p'-p) a) ↔ p'%p = 1 ∨ p'%p = p-1 :=
  (qdim_pos_iff hp (parameters h hc).1).trans (parameters h hc).2

end Toda.RSOS
